"""Make actual SolidCraft timelines, verify a dimension edit, then export analysis copies."""

import argparse
import gzip
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cli(*args):
    run = subprocess.run(
        ["solidcraft-cli", "run", *args], capture_output=True, text=True, timeout=180
    )
    if run.returncode:
        raise RuntimeError(run.stderr[-1000:] or run.stdout[-1000:])
    return json.loads(run.stdout)


def timeline(drawing, script, target=None, parameter=None):
    cmd = [script, "--in", drawing, "--results"]
    if target:
        cmd.extend(["--save", target, "--param", parameter])
    result = cli(*cmd)[-1]
    if result["omitted"] or not result["script"]["commands"]:
        raise ValueError(f"{drawing}: incomplete history")
    return result


def features(history):
    return [c["params"]["feature"] for c in history["script"]["commands"]]


def mm(value):
    return float(value.removesuffix("mm").strip())


def check_design(drawing, history, spec, edited):
    with ZipFile(drawing) as doc:
        saved = json.loads(doc.read("document.json"))
        if doc.testzip() or len(saved["features"]) != len(features(history)):
            raise ValueError("archive or feature count")
    items = features(history)
    if any(
        f.get("suppressed")
        or f["type"]
        not in {"box", "cylinder", "extrude", "sketch", "fillet", "chamfer"}
        for f in items
    ):
        raise ValueError("expected an editable constructive history")
    for f in items:
        if f["type"] in ("fillet", "chamfer") and (
            not f.get("edge_names") or not all(f["edge_names"])
        ):
            raise ValueError("finish lost the name of its support")
    at, key, new = spec["edit"]
    expected = [hole[:] for hole in spec["holes"]]
    holes = []
    for f in items:
        if f["type"] == "cylinder" and f["operation"] == "cut":
            if edited and f["id"] == at:
                expected[len(holes)][2] = new
            holes.append([*f["base"][:2], mm(f["radius"])])
    if holes != expected or edited and mm(items[at - 1][key]) != new:
        raise ValueError(
            f"unexpected bore or dimension after reload: {holes}, expected {expected}"
        )
    summary = cli("--in", drawing)
    if summary["body_count"] != 1 or not summary["bodies"][0]["closed"]:
        raise ValueError("a single closed body is required")
    solid = summary["bodies"][0]
    box = solid["bbox"]
    span = [b - a for a, b in zip(box["min"], box["max"])]
    if not all(
        math.isclose(x, y, rel_tol=1e-6)
        for x, y in zip(span, spec["span"], strict=True)
    ):
        raise ValueError(f"span {span} instead of {spec['span']}")
    return solid


def draw(src, folder, spec):
    folder.mkdir()
    opening = folder / "inspect.json"
    opening.write_text(
        json.dumps({"commands": [{"command": "timeline.export_script", "params": {}}]})
    )
    creation = folder / "create.json"
    creation.write_text(json.dumps(read(src)["script"]))
    path = folder / (src.stem + ".sc")
    cli(creation, "--save", path, "--results")
    original = timeline(path, opening)
    if len(features(original)) != len(read(src)["script"]["commands"]):
        raise ValueError("timeline length changed")
    at, key, new = spec["edit"]
    item = features(original)[at - 1]
    if (
        item["id"] != at
        or item["type"] not in {"fillet", "cylinder"}
        or key != "radius"
    ):
        raise ValueError("no matching editable radius")
    name = item["param_names"][0]
    before = digest(path)
    revised = folder / "edited.sc"
    timeline(path, opening, revised, f"{name}={new} mm")
    edited = timeline(revised, opening)
    if digest(path) != before or [
        "{}:{}".format(f["id"], f["type"]) for f in features(edited)
    ] != ["{}:{}".format(f["id"], f["type"]) for f in features(original)]:
        raise ValueError("source changed or edit altered the timeline topology")
    for label, file, exported in [
        ("source", path, original),
        ("edited", revised, edited),
    ]:
        summary = check_design(file, exported, spec, label == "edited")
        (folder / f"{label}.json").write_text(json.dumps(exported, indent=2) + "\n")
        cli("--in", file, "--out", folder / f"{label}.step")
        (folder / f"{label}.summary.json").write_text(
            json.dumps(summary, indent=2) + "\n"
        )
    v0, v1 = (
        read(folder / f"{label}.summary.json")["volume_mm3"]
        for label in ("source", "edited")
    )
    if math.isclose(v0, v1, rel_tol=1e-9):
        raise ValueError("the dimension did not change the body")
    return dict(
        parameter=name,
        before=mm(item[key]),
        after=new,
        features=len(features(original)),
        sha256=before,
        volume_mm3=v0,
        edited_volume_mm3=v1,
    )


def contact_certificate(path):
    maxima = []
    for line in (path / "placed.contacts.txt").read_text().splitlines():
        bits = line.split()
        bound = Fraction(bits[bits.index("bound_mm2") + 1])
        local = Fraction(bits[bits.index("local_mm2") + 1])
        if bound < 0 or local <= 0 or bound * 10**12 > local:
            raise ValueError("unverified local contact envelope")
        maxima.append((math.sqrt(bound), math.sqrt(bound / local)))
    if not maxima:
        raise ValueError("no recorded contact")
    return dict(
        count=len(maxima),
        max_mm=max(t[0] for t in maxima),
        max_relative=max(t[1] for t in maxima),
    )


def columns(exe, folder, label):
    path = folder / label
    path.mkdir()
    run = subprocess.run(
        [exe, folder / f"{label}.json", path / "placed", "--oriented"],
        capture_output=True,
        text=True,
        timeout=600,
    )
    if run.returncode:
        raise RuntimeError(run.stderr[-1200:])
    shutil.copyfile(folder / f"{label}.json", path / "placed.timeline.json")
    return column_receipt(path)


def column_receipt(path):
    audit = contact_certificate(path)
    body = read(path / "placed.body.json")
    return dict(
        parents=len(body["parents"]),
        interfaces=len(body["interfaces"]),
        regions=len(body["boundary_regions"]),
        construction="bounded_columns",
        finish="none",
        regularity="constructor_specific",
        contacts=audit,
        body_sha256=digest(path / "placed.body.json"),
    )


def cut(checker, source, target):
    run = subprocess.run(
        [checker, source, target], capture_output=True, text=True, timeout=600
    )
    if run.returncode:
        raise RuntimeError("material check inconclusive: " + run.stderr[-1200:])
    r = json.loads(run.stdout.strip().splitlines()[-1])
    if not all(math.isfinite(x) and x >= 0 for x in r.values()):
        raise ValueError("invalid OCCT measurement")
    return r


def compare(checker, folder, label):
    directory = folder / label
    native = directory / "placed.step"
    v = read(folder / f"{label}.summary.json")["volume_mm3"]
    if (directory / "placed.contacts.txt").exists():
        from contact_oracle import reconstruct

        # Always expose the result of the direct subtraction. A failed
        # Boolean operation between near-coincident faces is not a zero.
        try:
            direct = cut(checker, folder / f"{label}.step", native)
        except RuntimeError as err:
            direct = dict(inconclusive=str(err))
        bound = reconstruct(directory)
        if bound > v * 1e-6:
            raise ValueError(
                "the operand sweep cannot exclude material change above budget"
            )
        r = cut(checker, directory / "adjusted.step", native)
        r.update(direct=direct, swept_mm3=float(bound))
    else:
        r = cut(checker, folder / f"{label}.step", native)
    if not (
        v > 0
        and max(abs(r[f] / v - 1) for f in ("host", "native")) <= 1e-6
        and r["missing"] == 0
        and r["extra"] == 0
    ):
        raise ValueError(f"material discrepancy: {r} vs {v}")
    return r


def place(exe, folder, label, wide=None):
    path = folder / label
    out = subprocess.run(
        [exe, folder / f"{label}.json", path],
        capture_output=True,
        text=True,
        timeout=600,
    )
    if out.returncode:
        if wide and "host review requires undisplaced contacts" in out.stderr:
            return columns(wide, folder, label)
        raise RuntimeError(out.stderr[-1200:])
    count, pairs, regions, route, finish, regularity, bound = out.stdout.strip().split(
        "\t"
    )
    files = [path / f"placed.{ext}" for ext in ("body.json", "step", "timeline.json")]
    if read(files[2]) != read(folder / f"{label}.json") or len(
        read(files[0])["parents"]
    ) != int(count):
        raise ValueError("placement and timeline disagree")
    return dict(
        parents=int(count),
        interfaces=int(pairs),
        regions=int(regions),
        construction=route,
        finish=finish,
        regularity=regularity,
        bound=bound,
        body_sha256=digest(files[0]),
    )


def pack_companions(source, dest):
    files = [source / f"placed.{ext}" for ext in ("body.json", "step", "timeline.json")]
    for note in source.glob("placed.*.txt"):
        shutil.copyfile(note, dest / note.name)
    packed = any(f.stat().st_size > 1 << 20 for f in files)
    for f in files:
        if packed:
            data = gzip.compress(f.read_bytes(), compresslevel=6, mtime=0)
            if len(data) > 1 << 20:
                raise ValueError("compressed companion exceeds SolidCraft file budget")
            (dest / (f.name + ".gz")).write_bytes(data)
        else:
            shutil.copyfile(f, dest / f.name)
    return packed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("exporter", type=Path)
    parser.add_argument("names", nargs="*")
    parser.add_argument(
        "--wide",
        type=Path,
        help="Explicitly allow bounded contact placement by wide_columns",
    )
    parser.add_argument(
        "--material", type=Path, required=True, help="OCCT solid comparison tool"
    )
    args = parser.parse_args()
    args.work.mkdir(exist_ok=True, parents=True)
    spec = read(HERE / "designs.json")
    failed = []
    for name in args.names or spec:
        if name not in spec:
            raise ValueError("unknown drawing")
        final = args.work / name
        if final.exists():
            raise FileExistsError(final)
        try:
            with tempfile.TemporaryDirectory(dir=args.work) as tmp:
                folder = Path(tmp) / name
                report = draw(HERE / "histories" / (name + ".json"), folder, spec[name])
                for kind in ("source", "edited"):
                    report[kind] = place(
                        args.exporter.resolve(), folder, kind, args.wide
                    )
                    (folder / f"{kind}.verify.json").write_text(
                        json.dumps(compare(args.material, folder, kind))
                    )
                if report["source"]["body_sha256"] == report["edited"]["body_sha256"]:
                    raise ValueError("stale native geometry after editing")
                (folder / "checks.json").write_text(json.dumps(report, indent=2) + "\n")
                folder.rename(final)
            print(
                name, report["parameter"], report["source"]["parents"], "ok", flush=True
            )
        except Exception as exc:
            print(name, "FAILED", repr(exc), flush=True)
            failed.append(name)
    if failed:
        raise SystemExit("Failed: " + ", ".join(failed))


if __name__ == "__main__":
    main()
