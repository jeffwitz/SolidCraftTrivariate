"""Conforming cubic rational numerator spaces; glue only topological neighbours."""

from functools import lru_cache, reduce
import numpy as np
from scipy.interpolate import BSpline
from scipy.cluster.hierarchy import DisjointSet
from model import read, ROOT, check, shape, maps
from atlas_thb.domain import sides, net

INPUT = {
    "bridge": (
        "independent-rails/isolated/bridge.final.data",
        "866349447648fbbe341d10e18897dd1467e59056143f971e38b60bcc504127c1",
    ),
    "fan": (
        "turning/wide/fan.data",
        "471878964dd6644511375b975292d99d36575ad811e6ecb228c718941ae41f16",
    ),
}


class Mesh:
    def __init__(self, name):
        path, key = INPUT[name]
        check(ROOT / path, key)
        points, rows, self.faces, self.right = read(ROOT / path)
        self.exposed, _ = sides(rows, self.faces)
        self.nodes = np.array([points[i] for i in range(len(points))], float)
        self.cells = []
        for i in range(len(rows)):
            ids = np.array(sorted(set().union(*rows[i])))
            c = np.array([[r.get(j, 0) for j in ids] for r in rows[i]], float)
            self.cells.append((ids, c * self.nodes[ids, 3], c @ self.nodes[ids]))
        coords = self.nodes[:, :3] / self.nodes[:, 3:]
        self.extent = np.ptp(coords, axis=0).max()
        z = [x[2] / x[3] for x in points.values()]
        ends = min(z), max(z)
        self.caps = [[] for _ in rows]
        for i, rs in rows.items():
            h = net(rs, points)
            zz = h[:, 2] / h[:, 3]
            if len(h) != 64:
                assert min(zz) > ends[0] and max(zz) < ends[1]
                continue
            for k, s in np.ndindex(3, 2):
                if (i, k, s) not in self.exposed:
                    continue
                for top, z0 in enumerate(ends):
                    if np.all(np.take(zz.reshape(4, 4, 4), 3 * s, axis=k) == z0):
                        self.caps[i].append((k, s, top))
        self.groups = strips(self)


def sheared(h, k):
    if len(h) != 64:
        return False
    for d in set(range(3)) - {k}:
        t = np.full((2, 3), 0.5)
        t[:, d] = [0, 1]
        _, J, _ = maps(shape(t, 64), h)
        c = abs((J[:, k] * J[:, d]).sum(1))
        n = np.linalg.norm(J[:, k], axis=1) * np.linalg.norm(J[:, d], axis=1)
        if np.any(c > 0.99 * n):
            return True
    return False


GRADED = [1 / 32, 1 / 8, 1 / 2, 7 / 8, 31 / 32]


def strips(m):
    ds = DisjointSet((i, k) for i in range(len(m.cells)) for k in range(3))
    for i, j, d in m.faces:
        for k in range(3):
            if d != k:
                ds.merge((i, k), (j, k))
    out = {}
    for strip in ds.subsets():
        tri = False
        length = 0
        for i, k in strip:
            h = m.cells[i][2]
            xyz = h[:, :3] / h[:, 3:]
            if len(h) == 40 and k < 2:
                tri = True
                continue
            lines = (
                np.moveaxis(xyz.reshape(4, 4, 4, 3), k, 0).reshape(4, -1, 3)
                if len(h) == 64
                else xyz.reshape(10, 4, 3).transpose(1, 0, 2)
            )
            length = max(
                length, np.linalg.norm(np.diff(lines, axis=0), axis=-1).sum(0).max()
            )
        graded = any(sheared(m.cells[i][2], k) for i, k in strip)
        for key in strip:
            out[key] = (tri, length >= m.extent / 8, graded)
    return out


@lru_cache(None)
def line(mult):
    b = BSpline(np.repeat([0.0, 1.0], 4), np.eye(4), 3)
    if mult == 5:
        for knot in GRADED:
            b = b.insert_knot(knot)
    elif mult:
        b = b.insert_knot(0.5, mult)
    e = BSpline(b.t, np.eye(len(b.c)), 3)
    if mult == 5:
        for knot in GRADED:
            e = e.insert_knot(knot, 2)
        return b.c, [e.c[j : j + 4] for j in range(0, 18, 3)]
    if mult == 1:
        e = e.insert_knot(0.5, 2)
    return b.c, [e.c[j : j + 4] for j in ([0, 3] if mult else [0])]


def lattice(n):
    return np.array([(i, j) for i in range(n + 1) for j in range(i + 1)])


def index(p):
    i, j = p.T
    return i * (i + 1) // 2 + j


@lru_cache(None)
def triangle(split):
    # Triangular Bézier subdivision by restriction to the four half triangles.
    if not split:
        return np.eye(10), [np.eye(10)]
    t = lattice(3)
    T = np.zeros((28, 10))
    parts = []

    def basis(p):
        return shape(np.c_[p, np.zeros(len(p))], 40)[:, 0, ::4]

    a = basis(t / 3)
    for o, sign in [([0, 0], 1), ([3, 0], 1), ([3, 3], 1), ([6, 3], -1)]:
        p = o + sign * t
        idx = index(p)
        r = np.linalg.solve(a, basis(p / 6))
        r = np.rint(8 * r) / 8
        assert np.max(abs(a @ r - basis(p / 6))) < 1e-14
        T[idx] = r
        parts.append(np.eye(28)[idx])
    return T, parts


@lru_cache(None)
def templates(prism, mult):
    if prism:
        assert mult[0] == mult[1] and mult[0] in (0, 3)
        fs = [triangle(bool(mult[0])), line(mult[2])]
    else:
        fs = list(map(line, mult))
    P = reduce(np.kron, [a for a, _ in fs])
    parts = {}
    for key in np.ndindex(*(len(b) for _, b in fs)):
        E = reduce(np.kron, [b[k] for k, (_, b) in zip(key, fs)])
        sel = np.flatnonzero(E.any(0))
        parts[key] = (sel, E[:, sel])
    return P, parts


def edge(indices, axis, high, flip):
    if indices.ndim == 3:
        return np.take(indices, -1 if high else 0, axis=axis)
    n = {10: 3, 28: 6}[len(indices)]
    i, j = lattice(n).T
    assert axis in (0, 1)
    b = (i == n) if axis == 0 else ((i == j) if high != flip else (j == 0))
    return indices[b][:: -1 if flip else 1]


def build(m, level):
    if not level:
        return m.nodes, [
            {(0, 0, 0) if len(h) == 64 else (0, 0): cell}
            for cell in m.cells
            for h in [cell[2]]
        ]
    arrays = []
    nets = []
    specs = []
    start = 0
    for i, (_, _, h) in enumerate(m.cells):
        mult = tuple(
            (3 if tri else 1)
            if level == 3
            else (5 if level == 4 and graded else 1)
            if level in (2, 4) and long and not tri
            else 0
            for tri, long, graded in [m.groups[i, k] for k in range(3)]
        )
        P, parts = templates(len(h) == 40, mult)
        q = P @ h
        nets.append(q)
        dims = tuple(4 + j for j in mult) if len(h) == 64 else (-1, 4 + mult[2])
        arrays.append(np.arange(start, start + len(q)).reshape(dims))
        start += len(q)
        specs.append(parts)
    ds = DisjointSet(range(start))
    for i, j, d in m.faces:
        a = edge(arrays[i], d, True, i in m.right)
        b = edge(arrays[j], d, False, j in m.right)
        assert a.shape == b.shape
        for f, g in zip(a.flat, b.flat):
            ds.merge(int(f), int(g))
    _, src, inv = np.unique(
        [ds[k] for k in range(start)], return_index=True, return_inverse=True
    )
    all_h = np.vstack(nets)
    nodes = all_h[src]
    assert np.max(abs(nodes[inv] - all_h)) < 1e-10
    cells = []
    for a, parts in zip(arrays, specs):
        element = {}
        for k, (sel, E) in parts.items():
            ids = inv[a.ravel()[sel]]
            h = nodes[ids]
            element[k] = (ids, E * h[:, 3], E @ h)
        cells.append(element)
    return nodes, cells
