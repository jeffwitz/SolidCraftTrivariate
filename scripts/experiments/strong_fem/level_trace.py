"""One-way exact tensor restrictions on rectangular Q2 traces."""

from bisect import bisect_right
from fractions import Fraction as F
from itertools import product
import numpy as np
from scipy import sparse
from trace import Plane, lag, nodes
from leaf_geometry import intervals


def grids(d, n, aligned):
    coarse = []
    upper = []
    for length, foot, count in zip((d["L"], d["D"]), d["foot"], (3 * n, 2 * n)):
        knots = {F(length * j, count) for j in range(count + 1)}
        extra = {x + offset for x in foot for offset in (-F(1, 2), F(0), F(1, 2))}
        fine = sorted(knots | extra)
        coarse.append(fine if aligned else sorted(knots))
        upper.append(fine)
    return coarse, upper


def plane(boxes, grid):
    tiles = []
    params = []
    coords = []
    for i, box in enumerate(boxes):
        rect = box[:2]
        tiles.append(
            dict(id=str(i), d=[1, 1, 1], net=[[x, y, 1] for x, y in product(*rect)])
        )
        cuts = [[v for v in g if a <= v <= b] for g, (a, b) in zip(grid, rect)]
        if any((v[0], v[-1]) != iv for v, iv in zip(cuts, rect)):
            raise ValueError("incomplete rectangle")
        params.append(
            [[F(t - a, b - a) for t in values] for (a, b), values in zip(rect, cuts)]
        )
        coords.extend(product(*map(nodes, cuts)))
    p = Plane(tiles, 1, params)
    # Every shared upper edge has exactly the same physical Q2 nodes.
    p.positions = [coords[i] for i in p.free]
    if (
        len(set(coords)) != len(p.free)
        or not np.all(np.diff(p.P.indptr) == 1)
        or not np.all(p.P.data == 1)
        or any(p.positions[j] != xy for j, xy in zip(p.P.indices, coords))
    ):
        raise ValueError("unexpected in-plane dependencies")
    p.stats["elements"] = sum((len(x) - 1) * (len(y) - 1) for x, y in params)
    return p


def certify_intervals(base, fine):
    if any(a >= b for a, b in zip(base, base[1:])) or any(
        a >= b for a, b in zip(fine, fine[1:])
    ):
        raise ValueError("unordered cuts")
    if (
        len(base) < 2
        or len(fine) < 2
        or base[0] != fine[0]
        or base[-1] != fine[-1]
        or not set(base) <= set(fine)
    ):
        raise ValueError("non-nested trace")


def restriction(base, point, order=2):
    j = min(len(base) - 2, bisect_right(base, point) - 1)
    if j < 0 or point > base[-1]:
        raise ValueError("point outside support")
    a, b = base[j : j + 2]
    values = lag(F(point - a, b - a), order)
    w = {x: t for x, t in zip(nodes([a, b], order), values) if t}
    # Independent moment identities for all monomials through the field degree.
    for degree in range(order + 1):
        if sum(t * x**degree for x, t in w.items()) != point**degree:
            raise ValueError("polynomial mismatch")
    return w


def transfer(p, q, base, fine):
    for a, b in zip(base, fine):
        certify_intervals(a, b)
    ids = {pt: i for i, pt in enumerate(p.positions)}
    rows = []
    for i, xy in enumerate(q.positions):
        wx, wy = (restriction(g, t) for g, t in zip(base, xy))
        for (x, a), (y, b) in product(wx.items(), wy.items()):
            # Side clamp is imposed only on masters. A clamped slave cannot
            # depend on an interior master.
            if xy[0] == 0 and x != 0:
                raise ValueError("clamp conflict")
            rows.append((i, ids[x, y], float(a * b)))
    i, j, w = zip(*rows)
    T = sparse.csr_matrix((w, (i, j)), shape=(len(q.free), len(p.free)))
    if not np.allclose(T @ p.xy, q.xy, atol=1e-11, rtol=0):
        raise ValueError("coordinate reproduction")
    q.stats.update(
        trace_rows=T.shape[0],
        support=len(set(j)),
        depth=1,
        trace_width=int(np.max(np.diff(T.indptr))),
        interpolated=int(sum(np.diff(T.indptr) > 1)),
    )
    return T


def pressure(grid, iv):
    # Integrate Q2 polynomials exactly over the clipped interval.
    out = dict.fromkeys(nodes(grid), F(0))
    for a, b in intervals(grid):
        left, right = max(iv[0], a), min(iv[1], b)
        if left >= right:
            continue
        for x, w in zip(nodes([F(left), F(right)]), (1, 4, 1)):
            for y, v in restriction([a, b], x).items():
                out[y] += F(right - left, 6) * w * v
    if sum(out.values()) != iv[1] - iv[0]:
        raise ValueError("incomplete footprint load")
    return out


def layers(d, n, aligned):
    base, fine = grids(d, n, aligned)
    p = plane(d["boxes"][:1], base)
    # On a frame, a single native side may alternate between exposed and
    # joined portions. Separate those portions at existing analysis cuts.
    upper = []
    for box in d["boxes"][1:]:
        sides = [
            intervals({a, b} | {t for t in foot if a < t < b})
            for (a, b), foot in zip(box, d["foot"])
        ]
        upper.extend(product(*sides))
    q = plane(upper, fine)
    T = transfer(p, q, base, fine)
    load = None
    if d["load_z"] == d["H"]:
        fx, fy = (pressure(g, iv) for g, iv in zip(base, d["foot"]))
        load = np.array([float(fx[x] * fy[y]) for x, y in p.positions])
    t = np.linspace(0, 1, n // 2 + 1)
    z = d["H"]
    return dict(
        level=d,
        T=T,
        floor=load,
        layers=(p, q, z * (1 - (1 - t) ** 2), z + d["h"] * t**2),
    )
