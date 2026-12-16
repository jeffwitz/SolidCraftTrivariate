#!/usr/bin/env python3
"""Real sketch, native extrusion, one curved pick, host measurement and reopen.

Run in an isolated workspace prepared like individual_edges.py. Every visible
curved rim fragment is clicked independently on both ends of each extrusion.
"""

import json
import math
import sys

import runop
from individual_edges import (
    ROOT,
    HEIGHT,
    SIZE,
    command,
    check_body,
    exercise,
    inspect_plugin,
)


def line(*points, closed=False):
    return command("sketch.line", points=points, closed=closed, infer=False)


def arc(start, end, center=(0, 0)):
    return command("sketch.arc.center_point", center=center, start=start, end=end)


def spline(*points):
    return command(
        "sketch.spline.control_point", points=points, degree=3, control_polygon=False
    )


def length(dx, dy):
    return (
        sum(math.hypot(dx(t), dy(t)) for t in ((i + 0.5) / 4096 for i in range(4096)))
        / 4096
    )


def sketches():
    # Input commands, area, selected ids, path length and signed turn.
    pi = math.pi
    yield (
        "sector",
        [line([0, 20], [0, 0], [20, 0]), arc([20, 0], [0, 20])],
        100 * pi,
        {"a1"},
        10 * pi,
        pi / 2,
    )
    yield (
        "ring",
        [
            line([10, 0], [20, 0]),
            arc([20, 0], [0, 20]),
            line([0, 20], [0, 10]),
            arc([10, 0], [0, 10]),
        ],
        75 * pi,
        None,
        None,
        None,
    )
    yield (
        "arch",
        [
            line([0, 20], [0, 0], [30, 0], [30, 20]),
            spline([30, 20], [20, 25], [10, 25], [0, 20]),
        ],
        675,
        {"s1"},
        30,
        None,
    )
    diameter = line([-10, 0], [10, 0])
    yield (
        "semi",
        [diameter, arc([10, 0], [0, 10]), arc([0, 10], [-10, 0])],
        50 * pi,
        {"a1", "a2"},
        10 * pi,
        pi,
    )
    yield (
        "half",
        [diameter, arc([10, 0], [-10, 0])],
        50 * pi,
        {"a1#1", "a1#2"},
        10 * pi,
        pi,
    )
    yield (
        "wave",
        [
            line([0, 20], [0, 0], [30, 0], [30, 24]),
            spline([30, 24], [20, 24], [10, 20], [0, 20]),
        ],
        660,
        {"s1"},
        length(lambda t: 30, lambda t: 24 * t * (1 - t)),
        0,
    )
    yield (
        "round",
        [
            line([0, 0], [30, 0], [30, 15]),
            arc([30, 15], [25, 20], [25, 15]),
            line([25, 20], [0, 20], [0, 0]),
        ],
        575 + 25 * pi / 4,
        {"a1", "l2", "l3"},
        40 + 5 * pi / 2,
        pi / 2,
    )
    square = line([-20, -20], [20, -20], [20, 20], [-20, 20], closed=True)
    yield (
        "hole",
        [square, command("sketch.circle.center", center=[0, 0], radius=6)],
        1600 - 36 * pi,
        {f"c1#{i}" for i in range(1, 5)},
        12 * pi,
        -2 * pi,
    )
    # Each fitted quadrant has the cubic controls (6,0),(6,2),(3,4),(0,4)
    # up to reflections. Its area by Green's theorem is 18.3 mm².
    quadrant = length(lambda t: 9 * t * (2 - t), lambda t: 6 * (1 - t * t))
    yield (
        "periodic",
        [
            square,
            command(
                "sketch.spline.fit_point",
                points=[[-6, 0], [0, -4], [6, 0], [0, 4]],
                periodic=True,
            ),
        ],
        1600 - 4 * 18.3,
        {f"s1#{i}" for i in range(1, 5)},
        4 * quadrant,
        -2 * pi,
    )


def build(name, steps, area):
    start = [command("sketch.create", plane="XY", name=name), *steps]
    blank = str(ROOT / "empty.sc")
    code, _, rows, err = runop.run(
        blank, None, start + [command("sketch.inspect")], "probe", install=False
    )
    if code:
        raise ValueError(err)
    ids = [e["id"] for e in rows[-1]["curves"] if not e.get("construction", False)]
    doc = str(ROOT / (name + ".sc"))
    code, _, rows, err = runop.run(
        blank,
        doc,
        start
        + [
            command("sketch.constraint.fix", entities=ids, fixed=True),
            command("sketch.inspect"),
            command("sketch.finish"),
            runop.plugin(
                "extrude", dict(source_feature_id=1, height_mm=HEIGHT, operation="new")
            ),
            command("inspect.measure"),
            command("model.edges", body=runop.BODY),
        ],
        "build",
    )
    if code or rows[-5]["dof"] or not rows[-5]["fully_constrained"]:
        raise ValueError(f"{name} extrusion or sketch failed: {err}")
    if rows[-3]["result"]["body_status"] != "native":
        raise ValueError(f"{name} lost native status")
    volume = check_body(rows[-2], HEIGHT * area, 1e-5)
    return doc, volume, rows[-1]["edges"]


def arch_removal(op):
    # Independent normal offset of the parabola y=x²/60, clipped by
    # the original walls. Invert x=u-d*u/hypot(30,u) by contraction.
    n = 256
    volume = 0.0
    for i in range(n):
        t = (i + 0.5) / n
        d, dh = SIZE * t, SIZE
        if op == "fillet":
            angle = math.pi * t / 2
            d = SIZE * (1 - math.cos(angle))
            dh = SIZE * math.pi / 2 * math.cos(angle)
        for j in range(n):
            x = 15 * (j + 0.5) / n
            u = x
            for _ in range(10):
                u = x + d * u / math.hypot(30, u)
            volume += dh * ((u * u - x * x) / 60 + d * 30 / math.hypot(30, u))
    return 30 * volume / n**2


def sweep(name, steps, area, ids, path, turn):
    doc, volume, edges = build(name, steps, area)
    for z in (HEIGHT, 0):
        curved = [
            e
            for e in edges
            if all(abs(e[p][2] - z) < 1e-6 for p in ("mid", "start", "end"))
            and e["length"] > math.dist(e["start"], e["end"]) + 1e-6
        ]
        if not curved:
            raise ValueError(f"{name} missing curved rim at z={z}")
        for i, edge in enumerate(curved):
            if name == "ring":
                inner = math.hypot(*edge["mid"][:2]) < 15
                ids = {"a2" if inner else "a1"}
                path = math.pi * (5 if inner else 10)
                turn = math.pi / 2 * (-1 if inner else 1)
            for op in ("chamfer", "fillet"):
                # Integral of the parallel strip, L*d - signed_turn*d²/2.
                first, second = (
                    (0.5, 1 / 3)
                    if op == "chamfer"
                    else (1 - math.pi / 4, 5 / 3 - math.pi / 2)
                )
                expected = (
                    volume - arch_removal(op)
                    if name == "arch"
                    else volume - path * SIZE**2 * first + turn * SIZE**3 * second / 2
                )
                save = str(ROOT / f"{name}-{op}.sc") if z == HEIGHT and not i else None
                row = dict(
                    name=name, z=z, index=edge["index"], operation=op, expected=expected
                )
                try:
                    row["volume"], row["approximation"] = exercise(
                        doc,
                        edge,
                        op,
                        ids,
                        expected,
                        path,
                        tangent=name in ("semi", "round"),
                        save=save,
                    )
                except (ValueError, KeyError, OSError) as exc:
                    row["error"] = str(exc)
                yield row


def main():
    inspect_plugin()
    count = failures = 0
    with (ROOT / "curved-picks.jsonl").open("w") as log:
        for case in sketches():
            if sys.argv[2:] and case[0] not in sys.argv[2:]:
                continue
            for row in sweep(*case):
                print(json.dumps(row), file=log, flush=True)
                count += 1
                if "error" in row:
                    print(row, flush=True)
                    failures += 1
            print(f"{case[0]}  {count} edits so far, {failures} failures", flush=True)
    if failures or not count:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
