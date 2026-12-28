"""Two axis-aligned recipe operations to a regular native two-level solid."""

from fractions import Fraction as F
from itertools import product, combinations
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
from leaf_geometry import intervals


def recipe(k):
    return json.loads(Path(__file__).with_name("levels.json").read_text())[k]


def parse(commands):
    if len(commands) != 2 or any(c["command"] != "solid.box" for c in commands):
        raise ValueError("two rectangular prisms required")
    base, tool = [c["params"] for c in commands]
    kind = tool["operation"]
    if (
        base["operation"] != "new"
        or base["corner"] != [0, 0, 0]
        or kind not in ("join", "cut")
    ):
        raise ValueError("unsupported operation or frame")
    L, D, H = [base[n] for n in ("length", "width", "height")]
    x, y, z = tool["corner"]
    u, v, h = x + tool["length"], y + tool["width"], tool["height"]
    if not all(type(a) is int for a in (L, D, H, x, y, z, u, v, h)):
        raise ValueError("integer millimetres required")
    if not (0 < x < u < L and 0 < y < v < D and h > 0 and z > 0):
        raise ValueError("strict interior footprint required")
    if H != (z + h if kind == "cut" else z):
        raise ValueError("tool must meet the top exactly")
    # Disjoint frame strips. Top and bottom strips own the corners.
    frame = [((0, L), (0, y)), ((0, L), (v, D)), ((0, x), (y, v)), ((u, L), (y, v))]
    foot = ((x, u), (y, v))
    lo = ((0, L), (0, D), (0, z))
    upper = frame if kind == "cut" else [foot]
    boxes = [lo] + [(*rect, (z, z + h)) for rect in upper]
    area = (u - x) * (v - y)
    return dict(
        L=L,
        D=D,
        H=z,
        h=h,
        foot=foot,
        boxes=boxes,
        area=area,
        load_z=z if kind == "cut" else z + h,
        V=L * D * H + (-1 if kind == "cut" else 1) * area * h,
    )


def dims(k):
    return parse(recipe(k))


def region(boxes, i, axis, upper, rect):
    tangents = [a for a in range(3) if a != axis]

    def coord(a, t):
        left, r = boxes[i][a]
        f = F(t - left, r - left)
        return [f.numerator, f.denominator]

    return dict(
        parent=f"cell{i}",
        axis=axis,
        upper=upper,
        domain=[[coord(a, t) for t in iv] for a, iv in zip(tangents, rect)],
    )


def body(d):
    boxes = d["boxes"]
    parents = []
    for i, b in enumerate(boxes):
        parents.append(
            dict(
                id=f"cell{i}",
                shape=[2] * 3,
                degrees=[1] * 3,
                knots=[[[0, 1], [0, 1], [1, 1], [1, 1]]] * 3,
                controls=[[*p, 1] for p in product(*b)],
            )
        )
    for a, b in combinations(boxes, 2):
        if all(max(left, x) < min(r, y) for (left, r), (x, y) in zip(a, b)):
            raise ValueError("overlapping material")
    joins = []
    boundary = []
    for i, b in enumerate(boxes):
        for axis, upper in product(range(3), (False, True)):
            tangents = [a for a in range(3) if a != axis]
            rect = [b[a] for a in tangents]
            grid = [set(iv) for iv in rect]
            contacts = []
            for j, c in enumerate(boxes):
                if c[axis][not upper] != b[axis][upper]:
                    continue
                common = [
                    (max(b[a][0], c[a][0]), min(b[a][1], c[a][1])) for a in tangents
                ]
                if any(left >= r for left, r in common):
                    continue
                contacts.append(common)
                for g, iv in zip(grid, common):
                    g.update(iv)
                if upper:
                    joins.append(
                        dict(
                            first=region(boxes, i, axis, True, common),
                            second=region(boxes, j, axis, False, common),
                            orientation=dict(
                                swap=False, flip_first=False, flip_second=False
                            ),
                        )
                    )
            for patch in product(*map(intervals, grid)):
                if any(
                    all(
                        left <= x and y <= r
                        for (x, y), (left, r) in zip(patch, contact)
                    )
                    for contact in contacts
                ):
                    continue
                # Preserve the originating operation for every exposed face.
                on_tool = (
                    axis == 2
                    and upper
                    and b[2][1] == d["load_z"]
                    and patch == d["foot"]
                ) or (axis < 2 and i > 0 and b[axis][upper] in d["foot"][axis])
                role = ("cap_end" if upper else "cap_start") if axis == 2 else "lateral"
                lineage = dict(operation_id="tool" if on_tool else "stock", role=role)
                boundary.append(
                    dict(
                        region=region(boxes, i, axis, upper, patch),
                        lineage=lineage,
                        feature=role,
                        metadata={},
                    )
                )
    return dict(
        schema="native_nurbs_body_v1",
        parents=parents,
        interfaces=joins,
        boundary_regions=boundary,
        embedded_edges=[],
    )


def verify(k):
    d = dims(k)

    def read(suffix):
        return json.loads(Path(k + suffix).read_text())

    assert read(".commands.json") == recipe(k) and read(".native.json") == body(d)
    m = read(".material.json")
    host = read(".metrics.json")["bodies"]
    assert len(host) == 1 and host[0]["closed"]
    assert m["missing"] == m["extra"] == 0 and np.allclose(
        *m["bbox"], rtol=0, atol=1e-8
    )
    for volume in (host[0]["volume_mm3"], m["step"], m["native_step"]):
        assert abs(volume / d["V"] - 1) < 1e-6
    return d


if __name__ == "__main__":
    for k in sys.argv[1:]:
        Path(k + ".commands.json").write_text(json.dumps(recipe(k)))
        Path(k + ".native.json").write_text(json.dumps(body(dims(k))))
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
