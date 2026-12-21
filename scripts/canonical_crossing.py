#!/usr/bin/env python3
"""Wide native reader, immutable revision publisher and dedicated companion."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "scripts/experiments"
sys.path[:0] = [str(EXP / "recipe_hex"), str(EXP), str(ROOT)]
from cross_native import (  # noqa: E402
    CONTEXT,
    compile_edit,
    compile_native,
    design,
    encode,
    revise as revise,
)
from profiles import require  # noqa: E402
from src.nurbs_body.patch_step import step  # noqa: E402


def sha(data):
    return "sha256:" + hashlib.sha256(data).hexdigest()


def store(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as t:
        t.write(data)
    Path(t.name).replace(path)


def rows(m):
    return [
        dict(entry=e, target=t, ticks={k: int(v * 1000000) for k, v in values.items()})
        for e, t, values in design(m)
    ]


def revision(data):
    m = json.loads(data)
    require(
        m.get("context") == CONTEXT and encode(m) == data,
        "unsupported or noncanonical crossing revision",
    )
    return m


def replay(data, changes=None):
    m = revision(data)
    if changes:
        m, _, _ = compile_edit(m, changes)
    else:
        compile_native(m, replay=True)
    return m, step(m["body"]).encode()


def audit(path, preview):
    data = path.read_bytes()
    m, boundary = replay(data)
    store(preview, boundary)
    return dict(
        uuid=m["uuid"],
        revision=sha(data),
        context=CONTEXT,
        definition_reproduces_body=True,
        body_digest=m["body_digest"],
        edits=len(m["edits"]),
        engines=[e["engine"]["kind"] for e in m["edits"]],
        operations=[e["kind"] for e in m["edits"]],
    )


def keys(path, create=False):
    from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
    from cryptography.hazmat.primitives.serialization import (
        Encoding,
        PrivateFormat,
        NoEncryption,
        PublicFormat,
    )

    if create:
        key = Ed25519PrivateKey.generate()
        import os

        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
        with os.fdopen(fd, "wb") as f:
            f.write(key.private_bytes(Encoding.Raw, PrivateFormat.Raw, NoEncryption()))
    require(
        path.is_file() and not path.is_symlink() and not path.stat().st_mode & 0o077,
        "private profile key required",
    )
    key = Ed25519PrivateKey.from_private_bytes(path.read_bytes())
    return key, key.public_key().public_bytes(Encoding.Raw, PublicFormat.Raw).hex()


def sidecar(root, uuid, revision):
    require(
        re.fullmatch("[a-f0-9-]+", uuid)
        and re.fullmatch("sha256:[a-f0-9]{64}", revision),
        "invalid native identity",
    )
    return root / f"native-{uuid}-{revision[7:]}.json"


def signed(key, body):
    text = encode(body)
    return encode(dict(payload=text.decode(), signature=key.sign(text).hex()))


def witnesses(model, volume):
    """One interior sample per STEP support, taken on the exact native face."""
    from cross_native import definition
    from src.exact.bernstein import Q, value
    from src.nurbs_body.patch_step import patches

    _, stock = definition(model)
    x, X, y, Y, Z = map(float, stock.bounds)
    points = []
    for _, net, p, q in patches(model["body"]):
        c = value(value(net[: p + 1, : q + 1], Q(1, 2)), Q(1, 2))
        points.append(list(map(float, c[:3] / c[3])))
    require(points and volume > 0, "missing native witnesses")
    return dict(points=points, volume=float(volume), min=[x, y, 0], max=[X, Y, Z])


def publish(root, key, model, origin, volume):
    """Only sign the checked readback, never a caller-provided STEP or summary."""
    data = encode(model)
    revision = sha(data)
    uid = model["uuid"]
    dst = sidecar(root, uid, revision)
    require(
        not dst.is_symlink() and (not dst.exists() or dst.read_bytes() == data),
        "conflicting immutable revision",
    )
    if not dst.exists():
        store(dst, data)
    saved = dst.read_bytes()
    require(saved == data, "revision readback")
    native = json.loads(saved)
    boundary = step(native["body"]).encode()
    controls = witnesses(native, volume)
    name = "cross-" + revision[7:]
    chunk = 1 << 20
    parts = 0
    for start in range(0, len(boundary), chunk):
        store(root / f"{name}-{parts}.step", boundary[start : start + chunk])
        parts += 1
    result = dict(
        uuid=uid,
        revision=revision,
        controls=controls,
        rows=rows(model),
        step_sha256=sha(boundary),
        parts=parts,
    )
    store(root / (name + ".json"), signed(key, result))
    if origin is not None:
        store(
            root / "cross-ready.json", signed(key, dict(request=origin, result=result))
        )
    return result


def register(source, keyfile):
    """Re-authenticate a transferred revision locally, not an edit or migration."""
    root = source.parent
    require(
        not keyfile.resolve().is_relative_to(root.resolve())
        and not source.is_symlink(),
        "separate private key and regular sidecar required",
    )
    key, _ = keys(keyfile)
    data = source.read_bytes()
    model = json.loads(data)
    require(
        model.get("context") == CONTEXT
        and encode(model) == data
        and sidecar(root, model["uuid"], sha(data)) == source,
        "expected a canonical revision with its original name",
    )
    _, _, proof = compile_native(model, replay=True)
    return publish(root, key, model, None, proof["volume"])


def published(root, keyfile, uid, revision):
    sidecar(root, uid, revision)
    key, _ = keys(keyfile)
    base = root / ("cross-" + revision[7:])
    ticket = json.loads(base.with_suffix(".json").read_bytes())
    key.public_key().verify(
        bytes.fromhex(ticket["signature"]), ticket["payload"].encode()
    )
    approval = json.loads(ticket["payload"])
    data = b"".join(
        (root / f"{base.name}-{i}.step").read_bytes() for i in range(approval["parts"])
    )
    require(
        approval["uuid"] == uid
        and approval["revision"] == revision
        and approval["step_sha256"] == sha(data),
        "invalid shared projection",
    )
    return data


def prepare(root, keyfile, request, *, migration=None):
    require(
        not keyfile.resolve().is_relative_to(root.resolve()),
        "keep signing key outside the plugin grant",
    )
    key, _ = keys(keyfile)
    require(set(request) == {"uuid", "revision", "changes"}, "unexpected edit")
    uid = request["uuid"]
    src = sidecar(root, uid, request["revision"])
    require(src.is_file() and not src.is_symlink(), "missing revision")
    data = src.read_bytes()
    require(sha(data) == request["revision"], "modified revision")
    if migration:
        require(request["changes"] == {}, "separate migration and edit required")
        with tempfile.TemporaryDirectory() as work:
            frozen = Path(work) / "source.json"
            frozen.write_bytes(data)
            old = json.loads(
                subprocess.check_output(
                    [
                        migration,
                        "audit-native-feature",
                        frozen,
                        Path(work) / "source.step",
                    ]
                )
            )
            require(
                old["definition_reproduces_body"]
                and old["uuid"] == uid
                and old["revision"] == sha(data),
                "old revision mismatch",
            )
        m = json.loads(data)
    else:
        m = revision(data)
        require(request["changes"], "empty edit")
    require(m["uuid"] == uid, "UUID mismatch")
    if migration:
        updated, _, proof = compile_native(m)
    else:
        updated, _, proof = compile_edit(m, request["changes"])
    require(src.read_bytes() == data, "source changed during compilation")
    return publish(root, key, updated, request, proof["volume"])


def consume(folder, key):
    path = folder / "cross-request.json"
    current = path.with_suffix(".processing")
    try:
        path.replace(current)
    except FileNotFoundError:
        return False
    request = {}
    try:
        require(
            not current.is_symlink() and current.is_file(), "expected crossing edit"
        )
        request = json.loads(current.read_bytes())
        prepare(folder, key, request)
    except Exception as e:
        store(
            folder / "cross-error.json",
            encode(dict(request=request, error=str(e) or type(e).__name__)),
        )
    finally:
        current.unlink(missing_ok=True)
    return True


def main():
    p = argparse.ArgumentParser(description=__doc__)
    cmd = p.add_subparsers(dest="op", required=True)
    k = cmd.add_parser("key")
    k.add_argument("key", type=Path)
    k.add_argument("--create", action="store_true")
    a = cmd.add_parser("audit-native-feature")
    a.add_argument("source", type=Path)
    a.add_argument("step", type=Path)
    r = cmd.add_parser("register")
    r.add_argument("source", type=Path)
    r.add_argument("--key", type=Path, required=True)
    m = cmd.add_parser("migrate")
    m.add_argument("source", type=Path)
    m.add_argument("--key", type=Path, required=True)
    m.add_argument("--kernel", type=Path, required=True)
    args = p.parse_args()
    if args.op == "key":
        print(keys(args.key, args.create)[1])
        return
    if args.op == "audit-native-feature":
        print(json.dumps(audit(args.source, args.step)))
        return
    if args.op == "register":
        print(json.dumps(register(args.source, args.key)))
        return
    data = args.source.read_bytes()
    req = dict(uuid=json.loads(data)["uuid"], revision=sha(data), changes={})
    print(json.dumps(prepare(args.source.parent, args.key, req, migration=args.kernel)))


if __name__ == "__main__":
    main()
