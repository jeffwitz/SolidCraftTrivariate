"""Frozen cases. Source geometry and SolidCraft inputs share dimensions only."""

import json
import sys
import subprocess
from pathlib import Path
from math import pi


def part(k):
    if k.startswith("B"):
        x, y, r, h = (30, 20, 8, 10) if k == "B" else (24, 17, 6, 14)
        return dict(
            x=x, y=y, r=r, h=h, H=12, L=60, D=40, V=60 * 40 * 12 + pi * r * r * h
        )
    if k.startswith("S"):
        R, r, H, h = (10, 6, 30, 20) if k == "S" else (12, 8, 24, 18)
        return dict(x=0, y=0, r=r, h=h, H=H, R=R, V=pi * (R * R * H + r * r * h))
    # Frozen from tests/section_bridges/mixed.rs at 996b3a801.
    assert k in ("M", "M2", "M3", "M4", "M5", "M6", "M7", "M8")
    loops = [
        [[0, 0], [200, 0], [200, 140], [0, 140]],
        [
            [126, 62],
            [88, 62],
            [88, 30],
            [97, 30],
            [97, 53],
            [117, 53],
            [117, 30],
            [126, 30],
        ],
        [[185, 100], [161, 100], [161, 95], [180, 95], [180, 80], [185, 80]],
        [[143, 20], [147, 6], [158, 6], [165, 21]],
        [
            [48, 60],
            [48, 38],
            [62, 38],
            [62, 43],
            [53, 43],
            [53, 55],
            [62, 55],
            [62, 60],
        ],
    ]
    if k == "M3":
        loops = [[[x, y / 2] for x, y in loop] for loop in loops]
    height = 17
    if k in ("M4", "M5", "M6", "M7", "M8"):
        spec = json.loads(Path(__file__).with_name("independent.json").read_text())[k]
        loops = spec["loops"]
        height = spec["height"]
    if k == "M2":
        height = 24
        loops[3] = [[x + 4, y] for x, y in loops[3]]

    def area(poly):
        return (
            abs(sum(a * d - b * c for (a, b), (c, d) in zip(poly, poly[1:] + poly[:1])))
            / 2
        )

    return dict(
        loops=loops,
        H=height,
        L=loops[0][1][0],
        D=loops[0][2][1],
        V=height * (area(loops[0]) - sum(map(area, loops[1:]))),
    )


def cad(k, d):
    q = []

    def add(c, **p):
        q.append(dict(command=c, params=p))

    if "R" in d:
        add(
            "solid.cylinder",
            base=[0, 0, 0],
            height=d["H"],
            radius=d["R"],
            operation="new",
        )
    else:
        add(
            "solid.box",
            corner=[0, 0, 0],
            length=d["L"],
            width=d["D"],
            height=d["H"],
            operation="new",
        )
    if "loops" in d:
        for loop in d["loops"][1:]:
            add("sketch.create", plane="XY")
            add("sketch.line", points=loop, closed=True)
            add("sketch.finish")
            add("solid.extrude", distance=d["H"], operation="cut")
    else:
        add(
            "solid.cylinder",
            base=[d["x"], d["y"], d["H"]],
            height=d["h"],
            radius=d["r"],
            operation="join",
        )
    Path(k + ".commands.json").write_text(json.dumps(q, indent=2))
    subprocess.run(
        [
            "solidcraft-cli",
            "run",
            k + ".commands.json",
            "--save",
            k + ".sc",
            "--out",
            k + ".step",
            "--json-out",
            k + ".metrics.json",
        ],
        check=True,
    )


def cell(k, d):
    def polygon(j, p):
        name = "loop" + str(j)
        loop = dict(
            id=name, vertices=p, entity_ids=[f"{name}-e{i}" for i in range(len(p))]
        )
        if j:
            loop.update(
                operation_id=name + "-op", operation="remove", z_interval_mm=[0, d["H"]]
            )
        return loop

    def circle(x, y, r):
        a = [(1, 0), (0, 1), (-1, 0), (0, -1), (1, 0)]
        return [
            [
                [x + r * u, y + r * v, 1],
                [x + r * (u + s), y + r * (v + t), 1],
                [2 * (x + r * s), 2 * (y + r * t), 2],
            ]
            for (u, v), (s, t) in zip(a, a[1:])
        ]

    if "loops" in d:
        p = [polygon(i, g) for i, g in enumerate(d["loops"])]
        return [
            dict(
                family="sketch_layers_v2",
                base_operation_id="s-op",
                height_mm=d["H"],
                outer=p[0],
                operations=p[1:],
            )
        ]
    if "R" in d:
        shell = circle(0, 0, d["R"])
    else:
        a = [[0, 0, 1], [d["L"], 0, 1], [d["L"], d["D"], 1], [0, d["D"], 1]]
        shell = [list(e) for e in zip(a, a[1:] + a[:1])]
    disk = circle(d["x"], d["y"], d["r"])
    return [dict(spans=s) for s in [shell + disk, disk]]


if __name__ == "__main__":
    for k in sys.argv[1:]:
        d = part(k)
        print(k, d, flush=True)
        Path(k + ".cells.json").write_text(json.dumps(cell(k, d)))
        cad(k, d)
