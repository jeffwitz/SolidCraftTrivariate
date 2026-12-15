"""Identify local swept T junctions in a native body, in physical coordinates."""

from collections import defaultdict, Counter
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import sympy as sp

from tip_transition import change, copy_study


def candidates(body):
    """Group by oriented receiving face, independently of names and input order."""
    groups = defaultdict(list)
    for link in body["interfaces"]:
        a, b = link["first"], link["second"]
        for dst, src in ((a, b), (b, a)):
            if dst["domain"] != [[[0, 1], [1, 1]]] * 2:
                groups[dst["parent"], dst["axis"], dst["upper"]].append(
                    (dst, src, link)
                )
    for key in sorted(groups):
        yield key, groups[key]


def point(p, u, v, w):
    n, m, k = p["shape"]
    h = p["controls"][((u % n) * m + v % m) * k + w % k]
    return sp.Matrix(h[:3]) / h[3]


def frame(p, upper):
    """Covectors along the receiving sweep, the split and the extrusion."""
    i = -1 if upper else 0
    y = point(p, i, -1, -1) - point(p, i, 0, -1)
    z = point(p, i, 2, -1) - point(p, i, 2, 0)
    if y.dot(z) or not y.dot(y) or not z.dot(z):
        raise ValueError("need orthogonal end and extrusion directions")
    return sp.Matrix.hstack(y.cross(z), y, z).T


def transform(parent, matrix):
    net = sp.Matrix(parent["controls"])
    xyz = net[:, :3] * matrix.T
    controls = xyz.row_join(net[:, 3])
    scale = sp.ilcm(*(sp.denom(x) for x in controls))
    return dict(
        parent, controls=[list(map(int, row)) for row in (scale * controls).tolist()]
    )


def score(p, upper, side):
    """Squared sine at the source wall on the planar cap, in physical space."""
    i = -1 if upper else 0
    j = -1 if side else 0
    corner = point(p, i, j, -1)
    a = point(p, -2 if upper else 1, j, -1) - corner
    b = point(p, i, -2 if side else 1, -1) - corner
    size = a.dot(a) * b.dot(b)
    if not size:
        raise ValueError("singular endpoint frame")
    return 1 - a.dot(b) ** 2 / size


def propose(body, parents, key, links):
    name, axis, upper = key
    dst = parents[name]
    if axis != 0 or len(links) != 2 or dst["shape"][1] != 5:
        raise ValueError("need two transverse spans on one sweep face")
    if body.get("embedded_edges"):
        raise ValueError("embedded landmarks unsupported")
    unit = [[0, 1], [1, 1]]
    mid = dst["knots"][1][3]
    sources = []
    for side, (f, g, link) in enumerate(
        sorted(links, key=lambda x: sp.Rational(*x[0]["domain"][0][0]))
    ):
        interval = [mid, unit[1]] if side else [unit[0], mid]
        if (
            f["domain"] != [interval, unit]
            or g["domain"] != [unit, unit]
            or g["axis"] != 0
            or g["upper"] == upper
            or any(link["orientation"].values())
        ):
            raise ValueError("unsupported oriented subface cover")
        sources.append(g["parent"])
    ids = sources + [name]
    if len(set(ids)) != 3:
        raise ValueError("need three distinct charts")
    axes = frame(dst, upper)
    # A moved interface must never receive the same displacement twice.
    i = -1 if upper else 0
    _, m, k = dst["shape"]
    if (
        len(
            {
                axes.row(0).dot(point(dst, i, j, level))
                for j in range(m)
                for level in range(k)
            }
        )
        != 1
    ):
        raise ValueError("receiving face is already curved")
    local = dict(body, parents=[transform(parents[i], axes) for i in ids])
    # Other links remain visible to the exterior-cap checks.
    result = change(local)
    updated = {p["id"]: transform(p, axes.inv()) for p in result["parents"]}
    before, after = (
        [score(pool[i], not upper, not side) for side, i in enumerate(sources)]
        for pool in (parents, updated)
    )
    if not all(x < y for x, y in zip(before, after)):
        raise ValueError("both source angles must improve")
    return updated, dict(before=list(map(float, before)), after=list(map(float, after)))


def plan(body):
    parents = {p["id"]: p for p in body["parents"]}
    options = []
    report = []
    for key, links in candidates(body):
        record = dict(receiver=list(key))
        report.append(record)
        try:
            updated, angles = propose(body, parents, key, links)
        except ValueError as exc:
            record.update(status="skipped", reason=str(exc))
            continue
        record.update(parents=sorted(updated), squared_sine=angles)
        options.append((updated, record))
    usage = Counter(i for updated, _ in options for i in updated)
    disjoint = []
    for updated, record in options:
        if any(usage[i] > 1 for i in updated):
            record.update(status="skipped", reason="overlapping proposals")
        else:
            record["status"] = "pending"
            disjoint.append((updated, record))
    return disjoint, report


def apply_groups(body, groups):
    updates = {i: p for group, _ in groups for i, p in group.items()}
    return dict(body, parents=[updates.get(p["id"], p) for p in body["parents"]])


def certified(body, audit):
    options, report = plan(body)
    accepted = []

    def attempt(batch):
        if not batch:
            return
        if audit(apply_groups(body, accepted + batch)):
            accepted.extend(batch)
            for _, r in batch:
                r["status"] = "certified"
        elif len(batch) == 1:
            batch[0][1].update(status="skipped", reason="atlas audit refused")
        else:
            mid = len(batch) // 2
            attempt(batch[:mid])
            attempt(batch[mid:])

    attempt(options)
    return apply_groups(body, accepted), report


def run(source, out, audit):
    study = source.is_dir()
    data = json.loads(((source / "feature.json") if study else source).read_bytes())
    body = data.get("body", data)
    if out.exists() and any(out.iterdir()):
        raise ValueError("use a fresh output directory")
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out) as d:
        src = Path(d) / "input.json"
        candidate = Path(d) / "trial.json"
        src.write_text(json.dumps(dict(body=body)))

        def check(b):
            candidate.write_text(json.dumps(dict(body=b)))
            result = subprocess.run(
                [audit, src, candidate], capture_output=True, text=True
            )
            if result.returncode not in (0, 2):
                raise RuntimeError(result.stderr)
            if result.returncode:
                print(result.stderr)
            return result.returncode == 0

        new, report = certified(body, check)
        changed = any(row["status"] == "certified" for row in report)
        if changed:
            if study:
                copy_study(source, Path(d))
                (out / "feature.json").write_text(json.dumps(dict(body=new)))
                for name in ("job.json", "auto.json"):
                    (Path(d) / name).rename(out / name)
            else:
                (out / "body.json").write_text(json.dumps(new))
        (out / "report.json").write_text(
            json.dumps(dict(changed=changed, regions=report), indent=2)
        )
        return Counter(row["status"] for row in report), changed


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--audit", type=Path, default=Path("target/tip-audit"))
    args = parser.parse_args()
    counts, changed = run(args.source, args.output, args.audit.resolve())
    print(dict(counts), "changed", changed)
