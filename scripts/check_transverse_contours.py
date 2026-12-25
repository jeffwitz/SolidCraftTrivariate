"""Replay original dimensions as histories. Only the independent oracle uses OCCT."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from math import acos, pi, sqrt, isqrt
from fractions import Fraction
from pathlib import Path
import subprocess
import sys
from check_layered_columns import moved, compare

ROOT = Path(__file__).resolve().parents[1]


def commands(d):
    length, width, a, b, c, e, x, y, r = d
    return [
        dict(
            command="solid.box",
            params=dict(
                corner=[0, 0, 0], length=length, width=width, height=8, operation="new"
            ),
        ),
        dict(
            command="solid.box",
            params=dict(
                corner=[a, c, 8], length=b - a, width=e - c, height=8, operation="join"
            ),
        ),
        dict(
            command="solid.cylinder",
            params=dict(base=[x, y, 0], radius=r, height=16, operation="cut"),
        ),
    ]


def export_host(script, out, name):
    path = out / (name + ".commands.json")
    path.write_text(json.dumps(script))
    stats = out / (name + ".metrics.json")
    step = out / (name + ".host.step")
    subprocess.run(
        [
            "solidcraft-cli",
            "run",
            path,
            "--validation",
            "each_step",
            "--param-check",
            "strict",
            "--out",
            step,
            "--json-out",
            stats,
            "--quiet",
        ],
        check=True,
    )
    (body,) = json.loads(stats.read_text())["bodies"]
    plate = script[0]["params"]
    drill = script[-1]["params"]
    if not (
        body["closed"]
        and body["bbox"]["min"] == plate["corner"]
        and body["bbox"]["max"] == [plate["length"], plate["width"], drill["height"]]
        and body["face_types"].get("cylinder") == 1
    ):
        raise ValueError(f"{name}: inconsistent host geometry")
    return step, body["volume_mm3"]


def history(script):
    # Translate authored operations independently of the STEP reader.
    plate, level, tool = [op["params"] for op in script]
    length, width, h = plate["length"], plate["width"], plate["height"]
    left, bottom, z = level["corner"]
    right, top, rise = left + level["length"], bottom + level["width"], level["height"]
    x, y, start = tool["base"]
    radius = tool["radius"]
    if z != h or start != 0 or tool["height"] != h + rise:
        raise ValueError("unexpected intervals")

    def box(name, a, b, c, e):
        return dict(
            id=name,
            vertices=[[a, c], [b, c], [b, e], [a, e]],
            entity_ids=[name + str(i) for i in range(4)],
        )

    # The four quadrants are independent of the intersection positions.
    arcs = []
    for i, (u, v) in enumerate([(1, 0), (0, 1), (-1, 0), (0, -1)]):
        controls = [
            [x + radius * u, y + radius * v, 1],
            [x + radius * (u - v), y + radius * (u + v), 1],
            [2 * (x - radius * v), 2 * (y + radius * u), 2],
        ]
        arcs.append(
            dict(id=f"arc{i}", degree=2, knots=[0, 0, 0, 1, 1, 1], controls=controls)
        )
    return dict(
        family="sketch_layers_v2",
        height_mm=h,
        base_operation_id="stock",
        outer=box("outline", 0, length, 0, width),
        operations=[
            dict(
                box("level", left, right, bottom, top),
                operation_id="raise",
                operation="add",
                z_interval_mm=[h, h + rise],
            ),
            dict(
                id="tool",
                operation_id="bore",
                operation="remove",
                z_interval_mm=[0, h + rise],
                nurbs_entities=arcs,
            ),
        ],
    )


def oracle(d, ref):
    import FreeCAD as fc
    import Part

    length, width, a, b, c, e, x, y, r = d
    plate = Part.makeBox(length, width, 8)
    pad = Part.makeBox(b - a, e - c, 8, fc.Vector(a, c, 8))
    reference = (
        plate.fuse(pad)
        .cut(Part.makeCylinder(r, 18, fc.Vector(x, y, -1)))
        .removeSplitter()
    )
    reference.exportStep(str(ref))
    t = (a - x) / r
    return 8 * (
        length * width
        - pi * r * r
        + (b - a) * (e - c)
        - r * r * (acos(t) - t * sqrt(1 - t * t))
    )


def check_sources(body, dimensions):
    """Audit the original edge gap and all tool spans after STEP assembly."""
    _, _, left, _, bottom, top, x, y, r = dimensions
    half = isqrt(r * r - (left - x) ** 2)
    if half * half + (left - x) ** 2 != r * r:
        raise ValueError("the reference requires an integral half chord")
    intervals = {}
    for wall in body["boundary_regions"]:
        lineage = wall["lineage"]
        if "sketch_entity_id" not in lineage:
            continue
        key = lineage["sketch_entity_id"]
        source = wall["metadata"]["source_domain"]
        if source["entity_id"] != key:
            raise ValueError("incorrect source identity")
        a, b = sorted(
            Fraction(p["numerator"], p["denominator"])
            for p in source["oriented_subinterval"]
        )
        intervals.setdefault(key, []).append((a, b))
        if key.startswith("arc") and (lineage["operation_id"], lineage["role"]) != (
            "bore",
            "through_wall",
        ):
            raise ValueError("lost bore author")
    expected = {
        f"{kind}{i}": [(0, 1)] for kind in ("level", "outline", "arc") for i in range(4)
    }
    expected["level3"] = [
        (0, Fraction(top - y - half, top - bottom)),
        (Fraction(top - y + half, top - bottom), 1),
    ]
    for key, spans in intervals.items():
        merged = []
        for a, b in sorted(spans):
            if a == b:
                raise ValueError("empty source")
            if merged and merged[-1][1] == a:
                a = merged.pop()[0]
            merged.append((a, b))
        intervals[key] = merged
    if intervals != expected:
        raise ValueError(f"source intervals differ: {intervals}")


def run(exe, out, aligned=False):
    frame = dict(origin=[0, 0, 0], x=[1, 0, 0], y=[0, 1, 0], normal=[0, 0, 1])
    cases = {}
    for line in (
        (ROOT / "tests/regressions/concave_cells.jsonl").read_text().splitlines()
    ):
        item = json.loads(line)
        cases[item["name"]] = item["dimensions"]
    if len(cases) != 22:
        raise ValueError("unexpected review corpus")
    out.mkdir(parents=True)

    scripts = {name: commands(d) for name, d in cases.items()}
    refs = {name: export_host(script, out, name) for name, script in scripts.items()}

    def build(task):
        name, transformed = task
        data = history(scripts[name])
        stem = name + ("_placed" if transformed else "")
        src = out / (stem + ".json")
        src.write_text(json.dumps(moved(data) if transformed else data))
        flags = ["--aligned"] if aligned else []
        result = subprocess.run(
            [exe, src, out / stem, *flags], capture_output=True, text=True
        )
        return name, stem, transformed, result

    rows = []
    tasks = [(k, m) for m in [False, True] for k in cases]
    with ThreadPoolExecutor(max_workers=5) as pool:
        for name, stem, transformed, result in pool.map(build, tasks):
            row = dict(part=stem, status="refused", detail=result.stderr.strip())
            if not result.returncode:
                try:
                    ref = out / (name + "_reference.step")
                    check_sources(
                        json.loads((out / (stem + ".body.json")).read_text()),
                        cases[name],
                    )
                    expected = oracle(cases[name], ref)
                    row.update(
                        compare(
                            ref,
                            out / (stem + ".step"),
                            dict(frame=frame, features=[dict(z=[0, 8])]),
                            result,
                            transformed,
                        )
                    )
                    host_step, host_volume = refs[name]
                    host = compare(
                        host_step,
                        out / (stem + ".step"),
                        dict(frame=frame, features=[dict(z=[0, 8])]),
                        result,
                        transformed,
                    )
                    row.update(
                        solidcraft=host_volume,
                        host_step=host["reference"],
                        host_missing=host["missing"],
                        host_extra=host["extra"],
                    )
                    if not abs(host_volume / expected - 1) < 1e-6:
                        raise ValueError("wrong host volume")
                    if not abs(row["quadrature"] / expected - 1) < 1e-8:
                        raise ValueError("wrong integrated volume")
                    row.update(
                        analytic=expected,
                        status="complete",
                        detail=" / ".join(result.stdout.splitlines()[1:]),
                    )
                except Exception as exc:
                    row.update(status="wrong", detail=str(exc))
            print(stem, row["status"], row["detail"][:120], flush=True)
            rows.append(row)
    with (out / "crossings.csv").open("w") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=[
                "part",
                "status",
                "solidcraft",
                "host_step",
                "host_missing",
                "host_extra",
                "analytic",
                "quadrature",
                "native",
                "reference",
                "missing",
                "extra",
                "detail",
            ],
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    if any(row["status"] != "complete" for row in rows):
        raise SystemExit("incomplete or incorrect assembled bodies")


if __name__ == "__main__":
    sys.path.insert(0, sys.prefix + "/lib")
    import check_transverse_contours as replay

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--aligned", action="store_true")
    args = parser.parse_args()
    replay.run(args.exe.resolve(), args.out, args.aligned)
