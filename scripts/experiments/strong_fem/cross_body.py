"""Lift the shared section maps to the native body and check closure."""

import json
from itertools import product
from pathlib import Path
import subprocess
import sys
import numpy as np
from trace import Edge, F
from cross_geometry import commands, parse, sections

UNIT = (F(0), F(1))


def patch(name, net, z):
    deg = net["d"]

    def knots(n):
        return [[v, 1] for v in (0, 1) for _ in range(n + 1)]

    return dict(
        id=name,
        degrees=deg,
        shape=[n + 1 for n in deg],
        knots=list(map(knots, deg)),
        controls=[[x, y, h * w, w] for (x, y, w), h in product(net["net"], z)],
    )


def face(name, axis, upper, u=UNIT):
    return dict(
        parent=name,
        axis=axis,
        upper=upper,
        domain=[[[t.numerator, t.denominator] for t in s] for s in (u, UNIT)],
    )


def join(a, b, flip=False):
    return dict(
        first=a,
        second=b,
        orientation=dict(swap=False, flip_first=flip, flip_second=False),
    )


def boundary(region, op):
    role = (
        "lateral"
        if region["axis"] != 2
        else ("cap_end" if region["upper"] else "cap_start")
    )
    return dict(
        region=region,
        feature=role,
        lineage=dict(operation_id=op, role=role),
        metadata={},
    )


def sides(name, net):
    array = np.array(net["net"], object).reshape(2, -1, 3)
    for axis, hi in product(range(2), (False, True)):
        row = array.take(-int(hi), axis=axis)
        yield face(name, axis, hi), Edge(row, [0, 1, 2], 0)


def assemble(d, builder=sections):
    low, high, links = builder(d)
    parents = []
    shell = []
    joins = []
    limits = {i: v for i, j, v in links}
    for above, tiles in enumerate((low, high)):
        op = "pad" if above else "stock"
        unmatched = {}
        z = (d["H"], d["H"] + d["h"]) if above else (0, d["H"])
        for i, tile in enumerate(tiles):
            name = f"{op}{i}"
            parents.append(patch(name, tile, z))
            for side, e in sides(name, tile):
                key = tuple(sorted([e.p, e.q]))
                if key not in unmatched:
                    unmatched[key] = (
                        side,
                        e,
                        tile["d"][1] >= 2 and side["axis"] == 0 and not side["upper"],
                    )
                    continue
                other, f, _ = unmatched.pop(key)
                reverse = e.p == f.q
                assert all(
                    e.at(t) == f.at(1 - t if reverse else t)
                    for t in (F(j, 6) for j in range(7))
                )
                joins.append(join(other, side, reverse))
            shell.append(boundary(face(name, 2, bool(above)), op))
            start = limits.get(i, F(0))
            if not above and start < 1:
                shell.append(boundary(face(name, 2, True, (start, F(1))), op))
        for side, e, hole in unmatched.values():
            if not hole:
                box = d["foot"] if above else ((0, d["L"]), (0, d["D"]))
                if not any(e.p[j] == e.q[j] and e.p[j] in box[j] for j in (0, 1)):
                    raise ValueError("uncovered internal edge")
            shell.append(boundary(side, d.get("cut_id", "drill") if hole else op))
    for i, j, stop in links:
        joins.append(
            join(face(f"stock{i}", 2, True, (F(0), stop)), face(f"pad{j}", 2, False))
        )
    return dict(
        schema="native_nurbs_body_v1",
        parents=parents,
        interfaces=joins,
        boundary_regions=shell,
        embedded_edges=[],
    )


def verify(k):
    def read(s):
        return json.loads(Path(k + s).read_text())

    d = parse(commands(k))
    assert read(".commands.json") == commands(k) and read(".native.json") == assemble(d)
    m = read(".material.json")
    host = read(".metrics.json")["bodies"]
    assert len(host) == 1 and host[0]["closed"]
    assert m["missing"] == m["extra"] == 0 and np.allclose(
        *m["bbox"], rtol=0, atol=1e-8
    )
    for v in [m["step"], m["native_step"], host[0]["volume_mm3"]]:
        assert abs(v / d["V"] - 1) < 1e-6
    return d


if __name__ == "__main__":
    for case in sys.argv[1:]:
        data = commands(case)
        Path(case + ".native.json").write_text(json.dumps(assemble(parse(data))))
        Path(case + ".commands.json").write_text(json.dumps(data))
        subprocess.run(
            [
                "solidcraft-cli",
                "run",
                case + ".commands.json",
                "--save",
                case + ".sc",
                "--out",
                case + ".step",
                "--json-out",
                case + ".metrics.json",
            ],
            check=True,
        )
