"""Read-only, exact interface receipt on the stored single-layer-extrusion fillet fixture."""

from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json
import sys

b = json.loads(Path(sys.argv[1]).read_bytes())["body"]


def frac(q):
    return F(*q)


def domain(s):
    return [[frac(a), frac(z)] for a, z in s["domain"]]


parents = {p["id"]: p for p in b["parents"]}
cells = {}
for name, p in parents.items():
    deg = p["degrees"]
    kk = [[frac(v) for v in axis] for axis in p["knots"]]
    span = [sorted(set(v)) for v in kk]
    for knots, axis, d in zip(kk, span, deg):
        assert all(knots.count(u) == d for u in axis[1:-1])
    for key in product(*(range(len(axis) - 1) for axis in span)):
        limits = [tuple(axis[n : n + 2]) for axis, n in zip(span, key)]
        cells[name, key] = (p, limits)


def ends(cell, face):
    p, dd = cells[cell]
    axis = face["axis"]
    others = [i for i in range(3) if i != axis]
    k = cell[1]
    if dd[axis][int(face["upper"])] != int(face["upper"]):
        return False
    return all(
        a <= dd[i][0] and dd[i][1] <= h for i, (a, h) in zip(others, domain(face))
    )


def others(axis):
    return [i for i in range(3) if i != axis]


def facekey(axis, upper, uv, highest):
    it = iter(uv)
    return tuple(highest[d] * int(upper) if d == axis else next(it) for d in range(3))


def corners(cell, face):
    dom = domain(face)
    dd = cells[cell][1]
    return set(
        product(
            *[
                tuple((v - a) / (z - a) for v in dd[i])
                for i, (a, z) in zip(others(face["axis"]), dom)
            ]
        )
    )


def transform(uv, o, m):
    x, y = uv
    if o["swap"]:
        x, y = y, x
    return (m - x if o["flip_first"] else x, m - y if o["flip_second"] else y)


def lattice(cell, ax, upper):
    p, dd = cells[cell]
    deg = p["degrees"]
    key = cell[1]

    def val(uv):
        kk = facekey(ax, upper, uv, deg)
        i, j, k = [d * n + t for d, n, t in zip(deg, key, kk)]
        return p["controls"][(i * p["shape"][1] + j) * p["shape"][2] + k]

    dims = [deg[i] for i in others(ax)]
    return dims, {uv: val(uv) for uv in product(*(range(v + 1) for v in dims))}


def H(d, h, uv):
    out = [0] * 4
    bs = [
        [comb(n, i) * x**i * (1 - x) ** (n - i) for i in range(n + 1)]
        for n, x in zip(d, uv)
    ]
    for (i, j), v in h.items():
        w = bs[0][i] * bs[1][j]
        for k in range(4):
            out[k] += w * v[k]
    return out


joints = []
identity = {"swap": False, "flip_first": False, "flip_second": False}
for cell, (p, dd) in cells.items():
    name, key = cell
    for axis in range(3):
        nn = list(key)
        nn[axis] += 1
        right = (name, tuple(nn))
        if right in cells:
            joints.append((cell, axis, True, right, axis, False, identity))
for interface in b["interfaces"]:
    a, f, o = interface["first"], interface["second"], interface["orientation"]
    targets = [cell for cell in cells if cell[0] == f["parent"] and ends(cell, f)]
    for left in [cell for cell in cells if cell[0] == a["parent"] and ends(cell, a)]:
        want = {transform(z, o, 1) for z in corners(left, a)}
        matches = [cell for cell in targets if corners(cell, f) == want]
        assert len(matches) == 1
        right = matches[0]
        targets.remove(right)
        joints.append((left, a["axis"], a["upper"], right, f["axis"], f["upper"], o))
    assert not targets
local = {}
used = set()
graded = {}
for a, i, e, f, j, z, o in joints:
    assert not o["swap"]
    for side in ((a, i, e), (f, j, z)):
        assert side not in used
        used.add(side)
    d, h = lattice(a, i, e)
    g, k = lattice(f, j, z)
    bound = tuple(p + q for p, q in zip(d, g))
    graded[tuple(d), tuple(g)] = graded.get((tuple(d), tuple(g)), 0) + 1
    for s, t in product(*(range(n + 1) for n in bound)):
        uv = (F(s, bound[0]), F(t, bound[1]))
        h1 = H(d, h, uv)
        h2 = H(g, k, transform(uv, o, 1))
        assert all(h1[n] * h2[3] == h2[n] * h1[3] for n in range(3))

    def root(x):
        while x in local:
            x = local[x]
        return x

    for uv in product(range(3), repeat=2):
        v = root((a, facekey(i, e, uv, [2] * 3)))
        w = root((f, facekey(j, z, transform(uv, o, 2), [2] * 3)))
        if v != w:
            local[w] = v
nodes = {}
fixed = set()
for c in cells:
    keys = {root((c, k)) for k in product(range(3), repeat=3)}
    assert len(keys) == 27
    nodes[c] = keys
for region in b["boundary_regions"]:
    s = region["region"]
    for c in cells:
        if c[0] == s["parent"] and ends(c, s):
            side = (c, s["axis"], s["upper"])
            assert side not in used
            used.add(side)
            if region["feature"] == "start":
                fixed.update(
                    root((c, facekey(s["axis"], s["upper"], uv, [2] * 3)))
                    for uv in product(range(3), repeat=2)
                )
assert len(used) == 6 * len(cells)
dofs = len(set.union(*nodes.values()))
print(
    "cells",
    len(cells),
    "joints",
    len(joints),
    "exterior",
    len(used) - 2 * len(joints),
    "scalar",
    dofs,
    "fixed scalar",
    len(fixed),
    "vector free",
    3 * (dofs - len(fixed)),
)
print("trace degree pairs", graded)
