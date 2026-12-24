"""Nested rational Q2/Q3 face ties using the actual homogeneous denominators."""

from fractions import Fraction as F
from itertools import product
import numpy as np
from scipy import sparse
from cross_geometry import sections
from cycle_grid import contacts, propagate
from level_trace import restriction
from trace import Plane, nodes, basis1


def refined(grid, end):
    local = [t / end for t in grid if t < end] + [F(1)]
    return sorted(set(local) | {local[1] / 2, (1 + local[-2]) / 2})


def grids(low, links, n, aligned):
    cuts = [F(i, n) for i in range(n + 1)]
    lower = [[set(cuts), set(cuts)] for _ in low]
    upper = []
    seeds = []
    for i, j, stop in links:
        assert j == len(upper)
        a, b = refined(cuts, stop), refined(cuts, F(1))
        upper.append([a, b])
        seeds.extend(((i, 0), t * stop) for t in a)
        seeds.extend(((i, 1), t) for t in b)
    if aligned:
        whole, partial = contacts(Plane(low, 1))
        if partial:
            raise ValueError("unexpected in-plane partial contact")
        for (i, d), extra in propagate(whole, seeds).items():
            lower[i][d].update(extra)
    return [[sorted(x), sorted(y)] for x, y in lower], upper


def homogeneous(tile, u, v):
    a, b, _ = tile["d"]
    h = np.array(tile["net"], object).reshape(a + 1, b + 1, 3)
    return basis1(a, u) @ h.transpose(2, 0, 1) @ basis1(b, v)


def check_map(source, target, stop):
    if not 0 < stop <= 1 or any(
        tile["d"] not in ([1, 1, 1], [1, 2, 1], [1, 3, 1]) for tile in (source, target)
    ):
        raise ValueError("unsupported contact")
    ratio = None
    degree = max(source["d"][1], target["d"][1])
    for u, v in product((F(0), F(1)), (F(j, degree) for j in range(degree + 1))):
        a = homogeneous(source, stop * u, v)
        b = homogeneous(target, u, v)
        if min(a[2], b[2]) <= 0:
            raise ValueError("bad weight")
        if ratio is None:
            ratio = a[2] / b[2]
        if not np.array_equal(a, b * ratio):
            raise ValueError("incompatible homogeneous maps")


def local_rows(p, q, i, j, stop):
    if p.degree != q.degree:
        raise ValueError("incompatible field degree")
    check_map(p.tiles[i], q.tiles[j], stop)
    source = p.grids[i]
    fine = q.grids[j]
    master = p.P.indices[p.ids[i]]
    slave = q.P.indices[q.ids[j]]
    weights = {}
    for (a, u), (b, v) in product(*[enumerate(nodes(g, p.degree)) for g in source]):
        w = homogeneous(p.tiles[i], u, v)[2]
        if w <= 0:
            raise ValueError("nonpositive weight")
        weights[u, v] = (master[a, b], w)
    axes = []
    for coarse, g, end in zip(source, fine, (stop, F(1))):
        mapped = [t * end for t in g]
        if (
            mapped[0] != 0
            or mapped[-1] != end
            or not {t for t in coarse if t <= end} <= set(mapped)
        ):
            raise ValueError("trace crosses a coarse break")
        axes.append(
            [(t, restriction(coarse, t, p.degree)) for t in nodes(mapped, p.degree)]
        )
    for (a, (u, wx)), (b, (v, wy)) in product(*map(enumerate, axes)):
        den = homogeneous(p.tiles[i], u, v)[2]
        row = {}
        for (x, r), (y, s) in product(wx.items(), wy.items()):
            idx, w = weights[x, y]
            row[idx] = r * s * w / den
        if sum(row.values()) != 1:
            raise ValueError("weight reproduction failed")
        yield slave[a, b], row


def transfer(p, q, links):
    for plane in (p, q):
        if not np.all(np.diff(plane.P.indptr) == 1) or not np.all(plane.P.data == 1):
            raise ValueError("in-plane ties must be identifications")
        plane.stats["elements"] = sum(
            (len(x) - 1) * (len(y) - 1) for x, y in plane.grids
        )
    if sorted(j for _, j, _ in links) != list(range(len(q.tiles))):
        raise ValueError("incomplete pad incidence")
    rows = {}
    repeats = 0
    for i, j, stop in links:
        for index, row in local_rows(p, q, i, j, stop):
            if index in rows:
                repeats += 1
                if rows[index] != row:
                    raise ValueError("inconsistent shared trace")
            rows[index] = row
    if set(rows) != set(range(len(q.free))):
        raise ValueError("missing trace")
    a, b, w = zip(
        *((a, b, float(w)) for a, row in rows.items() for b, w in row.items())
    )
    T = sparse.csr_matrix((w, (a, b)), shape=(len(q.free), len(p.free)))
    if not np.allclose(T @ p.xy, q.xy, atol=1e-11, rtol=0):
        raise ValueError("coordinate reproduction")
    q.stats.update(
        trace_rows=len(rows),
        support=len(set(b)),
        depth=1,
        trace_width=int(max(np.diff(T.indptr))),
        interpolated=int(sum(np.diff(T.indptr) > 1)),
        shared=repeats,
    )
    return T


def layers(d, n, aligned, builder=sections, degree=2):
    low, high, links = builder(d)
    lower, upper = grids(low, links, n, aligned)
    p, q = Plane(low, 1, lower, degree), Plane(high, 1, upper, degree)
    T = transfer(p, q, links)
    if aligned and q.stats["trace_width"] != 1:
        raise ValueError("control does not match")
    t = np.linspace(0, 1, n + 1)
    z = d["H"]
    return dict(
        level=d,
        T=T,
        floor=None,
        layers=(p, q, z * (1 - (1 - t) ** 2), z + d["h"] * t**2),
    )
