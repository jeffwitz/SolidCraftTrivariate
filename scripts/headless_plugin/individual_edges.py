#!/usr/bin/env python3
"""Exercise individual host picks in isolated SolidCraft CLI sessions.

Prepare WORKSPACE with build.sh and empty_document.py as described in
docs/capabilities/selective-stock-edges.md. Every edit starts from a
freshly opened, untreated native extrusion. No imported model is needed.
"""

import hashlib
import json
import math
from pathlib import Path
import sys

import runop

ROOT = Path(sys.argv[1]).resolve()
runop.NW = str(ROOT)
HEIGHT = 10
SIZE = 0.5
BOX = [(0, 0), (32, 0), (32, 20), (0, 20)]
# Name, exterior, optional through opening. Target the inner rim when present.
CASES = [
    ("box", BOX, []),
    ("trap", [(0, 0), (32, 0), (17, 20), (0, 20)], []),
    ("tilt", [(0, 0), (32, 0), (21, 20), (0, 20)], []),
    ("skew", [(0, 0), (35, 0), (29, 8), (6, 8)], []),
    ("clip", [(0, 0), (32, 0), (32, 12), (26, 20), (0, 20)], []),
    ("el", [(0, 0), (32, 0), (32, 10), (14, 10), (14, 20), (0, 20)], []),
    ("notch", [(0, 0), (36, 0), (36, 20), (24, 20), (18, 12), (12, 20), (0, 20)], []),
    ("window", BOX, [(8, 6), (24, 6), (24, 14), (8, 14)]),
    ("slot", BOX, [(8, 6), (24, 6), (18, 14), (8, 14)]),
    # Further probes retained after the original nine-sketch sweep.
    ("slant", [(0, 0), (37, 3), (29, 21), (2, 15)], []),
    ("hex", [(0, 5), (7, 0), (29, 0), (36, 8), (31, 21), (0, 21)], []),
    ("v", [(0, 0), (39, 0), (39, 24), (28, 24), (19, 13), (11, 24), (0, 24)], []),
    ("inner", BOX, [(7, 6), (22, 5), (24, 13), (10, 15)]),
]


def command(name, /, **params):
    return {"command": name, "params": params}


def lines(points, prefix):
    ids = [f"{prefix}{i + 1}" for i in range(len(points))]
    return [
        command("sketch.line", points=points, closed=True, ids=ids, infer=False),
        command("sketch.constraint.fix", entities=ids, fixed=True),
    ]


def area(points):
    return (
        sum(a[0] * b[1] - a[1] * b[0] for a, b in zip(points, points[1:] + points[:1]))
        / 2
    )


def check_body(row, expected, tolerance):
    (body,) = row["bodies"]
    if not body["closed"] or not math.isclose(
        body["volume_mm3"], expected, rel_tol=0, abs_tol=tolerance
    ):
        raise ValueError(
            f"measured {body['volume_mm3']}, closed={body['closed']}, expected {expected}"
        )
    return body["volume_mm3"]


def stock(name, outer, inner):
    steps = [
        command("sketch.create", plane="XY", name=name),
        *lines(outer, "l"),
        *(lines(inner, "t") if inner else []),
        command("sketch.inspect"),
        command("sketch.finish"),
        runop.plugin(
            "extrude", dict(source_feature_id=1, height_mm=HEIGHT, operation="new")
        ),
        command("inspect.measure"),
        command("model.edges", body=runop.BODY),
    ]
    doc = ROOT / (name + ".sc")
    code, _, rows, err = runop.run(str(ROOT / "empty.sc"), str(doc), steps, "stock")
    if code or rows[-5]["dof"] or not rows[-5]["fully_constrained"]:
        raise ValueError(f"{name} extrusion or sketch failed: {err}")
    if rows[-3]["result"]["body_status"] != "native":
        raise ValueError("extrusion did not return a native body")
    volume = check_body(rows[-2], HEIGHT * (area(outer) - area(inner)), 1e-6)
    return str(doc), volume, rows[-1]["edges"]


def on_side(a, b, point):
    # Diagnostic association only. The plugin resolves the current host index.
    return (
        abs(point[2] - HEIGHT) < 1e-6
        and abs(math.dist(a, point[:2]) + math.dist(b, point[:2]) - math.dist(a, b))
        < 1e-7
    )


def removal(points, i, inner, op):
    # Independent area oracle. Intersect the inward parallel with the two
    # adjacent lines. The swept section has area L*d + slope*d**2/2.
    a, b = points[i], points[(i + 1) % len(points)]
    length = math.dist(a, b)
    tx, ty = ((q - p) / length for p, q in zip(a, b))

    def slide(p, q):
        x, y = q[0] - p[0], q[1] - p[1]
        return (tx * x + ty * y) / (tx * y - ty * x)

    slope = slide(b, points[(i + 2) % len(points)]) - slide(a, points[i - 1])
    if inner:
        slope = -slope
    # Integrals of d and d**2 over a unit height.
    first, second = (
        (0.5, 1 / 3) if op == "chamfer" else (1 - math.pi / 4, 5 / 3 - math.pi / 2)
    )
    return length * first * SIZE**2 + slope * second * SIZE**3 / 2


def exercise(doc, edge, op, entity, expected, length, *, tangent=False, save=None):
    args = {
        "selection": [{"type": "edge", "body": runop.BODY, "index": edge["index"]}],
        "whole_cap_contour": False,
        "tangent_chain": tangent,
        "radius_mm" if op == "fillet" else "distance_mm": SIZE,
    }
    code, _, rows, err = runop.run(
        doc, save, [runop.plugin(op, args), command("inspect.measure")], "pick"
    )
    if code:
        raise ValueError(str(err))
    result = rows[-2]["result"]
    if result["body_status"] != "native" or result["operation"] != op:
        raise ValueError("unexpected treatment")
    digest = result["revision"].removeprefix("sha256:")
    revision = ROOT / "companion" / f"native-{result['uuid']}-{digest}.json"
    data = revision.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("native revision digest mismatch")
    regions = json.loads(data)["body"]["boundary_regions"]
    treated = {
        r["lineage"]["sketch_entity_id"]
        for r in regions
        if r["lineage"]["role"] in ("cap_fillet", "cap_chamfer")
    }
    if treated != ({entity} if isinstance(entity, str) else entity):
        raise ValueError(f"treated {treated}, expected only {entity}")
    approx = result["approximation"]
    tolerance = 1e-5
    if approx:
        num, den = approx["bound_mm"]
        tolerance += (length + 2 * SIZE) * SIZE * num / den
    actual = check_body(rows[-1], expected, tolerance)
    if save:
        code, _, rows, err = runop.run(
            save, None, [command("inspect.measure")], "reopen", install=False
        )
        if code:
            raise ValueError(f"reopen failed: {err}")
        check_body(rows[-1], expected, tolerance)
    return actual, approx


def sweep(name, outer, inner):
    doc, volume, edges = stock(name, outer, inner)
    rim = inner or outer
    for i, a in enumerate(rim):
        b = rim[(i + 1) % len(rim)]
        entity = ("t" if inner else "l") + str(i + 1)
        fragments = [
            e
            for e in edges
            if all(on_side(a, b, e[k]) for k in ("start", "mid", "end"))
        ]
        if abs(sum(e["length"] for e in fragments) - math.dist(a, b)) > 1e-6:
            raise ValueError(f"{name} incomplete host coverage of {entity}")
        for e in fragments:
            for op in ("chamfer", "fillet"):
                expected = volume - removal(rim, i, bool(inner), op)
                row = dict(
                    name=name,
                    entity=entity,
                    index=e["index"],
                    operation=op,
                    expected=expected,
                )
                try:
                    row["volume"], row["approximation"] = exercise(
                        doc, e, op, entity, expected, math.dist(a, b)
                    )
                except (ValueError, KeyError, OSError) as exc:
                    row["error"] = str(exc)
                yield row


def inspect_plugin():
    plugin = ROOT / "stage" / "solidcraft-trivariate"
    code, _, rows, err = runop.run(
        str(ROOT / "empty.sc"),
        None,
        [command("plugin.inspect", path=str(plugin))],
        "inspect",
        install=False,
    )
    if code:
        raise SystemExit(err)
    runop.APPROVAL = rows[0]["approval"]


def main():
    inspect_plugin()
    count = failures = 0
    with (ROOT / "edge-picks.jsonl").open("w") as stream:
        for case in CASES:
            if sys.argv[2:] and case[0] not in sys.argv[2:]:
                continue
            for row in sweep(*case):
                print(json.dumps(row), file=stream, flush=True)
                count += 1
                if "error" in row:
                    print(row, flush=True)
                    failures += 1
            print(f"{case[0]}  {count} picks so far, {failures} failures", flush=True)
    if failures or not count:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
