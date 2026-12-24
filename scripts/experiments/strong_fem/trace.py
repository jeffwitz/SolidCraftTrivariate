"""Offline rational C0 trace elimination on extruded native spans."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from bisect import bisect_right
import numpy as np
from scipy import sparse as sp


def lag(s, degree=2):
    if degree == 3:
        t = 3 * s
        return (
            (1 - t) * (2 - t) * (3 - t) / 6,
            t * (2 - t) * (3 - t) / 2,
            t * (t - 1) * (3 - t) / 2,
            t * (t - 1) * (t - 2) / 6,
        )
    if degree != 2:
        raise ValueError("unsupported field degree")
    return ((1 - s) * (1 - 2 * s), 4 * s * (1 - s), s * (2 * s - 1))


def gradient(s, degree=2):
    if degree == 3:
        t = 3 * s
        return np.array(
            [
                (-11 + 12 * t - 3 * t * t) / 2,
                (6 - 10 * t + 3 * t * t) * 1.5,
                (-3 + 8 * t - 3 * t * t) * 1.5,
                (2 - 6 * t + 3 * t * t) / 2,
            ]
        )
    if degree != 2:
        raise ValueError("unsupported field degree")
    return np.array([4 * s - 3, 4 - 8 * s, 4 * s - 1])


def nodes(grid, degree=2):
    return [
        a + (b - a) * F(i, degree)
        for a, b in zip(grid, grid[1:])
        for i in range(degree)
    ] + [grid[-1]]


class Edge:
    def __init__(self, net, ids, index, grid=None, degree=2):
        self.degree = degree
        self.ids, self.index = ids, index
        self.net = np.asarray(net, dtype=object)
        self.cover = []
        self.p, self.q = self.at(F(0)), self.at(F(1))
        assert self.p != self.q
        self.linear = all(
            self.at(t) == tuple(a + t * (b - a) for a, b in zip(self.p, self.q))
            for t in (F(i, len(self.net)) for i in range(1, len(self.net)))
        )
        grid = grid or [F(0), F(1)]
        self.grid = grid
        self.w = [self.eval(t)[2] for t in nodes(grid, degree)]

    def eval(self, t):
        b = basis1(len(self.net) - 1, t)
        return b @ self.net

    def at(self, t):
        x, y, w = self.eval(t)
        return x / w, y / w

    def field(self, t):
        d = self.degree
        n = (len(self.ids) - 1) // d
        k = min(n - 1, bisect_right(self.grid, t) - 1)
        denom = self.eval(t)[2]
        return {
            int(self.ids[j + d * k]): a * self.w[j + d * k] / denom
            for j, a in enumerate(
                lag((t - self.grid[k]) / (self.grid[k + 1] - self.grid[k]), d)
            )
            if a
        }


def linear_pairs(edges):
    groups = defaultdict(list)
    for e in edges:
        (x, y), (u, v) = e.p, e.q
        key = (None, x) if x == u else ((v - y) / (u - x), y - x * (v - y) / (u - x))
        groups[key].append(e)
    for (m, _), group in groups.items():
        d = int(m is None)
        for a, b in combinations(group, 2):
            x, y = a.p[d], a.q[d]
            u, v = b.p[d], b.q[d]
            lo, hi = max(min(x, y), min(u, v)), min(max(x, y), max(u, v))
            if hi > lo:
                yield (
                    a,
                    b,
                    ((lo - x) / (y - x), (hi - x) / (y - x)),
                    ((lo - u) / (v - u), (hi - u) / (v - u)),
                )


def pairs(edges):
    # Candidate matching on the prescribed planar cell decomposition only.
    # Require exact trace agreement below, irrespective of how a pair was found.
    yield from linear_pairs([e for e in edges if e.linear])
    other = [e for e in edges if not e.linear]
    endpoints = defaultdict(list)
    for e in other:
        endpoints[(e.p, e.q)].append((e, (F(0), F(1))))
        endpoints[(e.q, e.p)].append((e, (F(1), F(0))))
    for a in other:
        for n in (1, 2, 4):
            pts = [a.at(F(i, n)) for i in range(n + 1)]
            for j, ends in enumerate(zip(pts, pts[1:])):
                for b, iv in endpoints[ends]:
                    if b is a or (n == 1 and a.index > b.index):
                        continue
                    if a.at(F(2 * j + 1, 2 * n)) == b.at(F(1, 2)):
                        yield a, b, (F(j, n), F(j + 1, n)), iv


def addto(row, k, v):
    row[k] = row.get(k, 0) + v
    if not row[k]:
        del row[k]


def eliminate(rows, ndof):
    piv = {}
    for row in sorted(rows, key=len):
        r = row.copy()
        while r:
            known = next((x for x in r if x in piv), None)
            if known is None:
                k = max(r, key=lambda i: (abs(r[i]), i))
                factor = r.pop(k)
                piv[k] = {i: -v / factor for i, v in r.items()}
                break
            factor = r.pop(known)
            for i, v in piv[known].items():
                addto(r, i, v * factor)
    free = [i for i in range(ndof) if i not in piv]
    lift = [None] * ndof
    for i, k in enumerate(free):
        lift[k] = {i: F(1)}
    for k in reversed(piv):
        r = {}
        for i, v in piv[k].items():
            for j, w in lift[i].items():
                addto(r, j, v * w)
        lift[k] = r
        assert sum(r.values()) == 1
    for row in rows:
        rem = {}
        for i, v in row.items():
            for j, w in lift[i].items():
                addto(rem, j, v * w)
        assert not rem
    i, j, v = zip(
        *((k, left, float(val)) for k, r in enumerate(lift) for left, val in r.items())
    )
    return sp.csr_matrix((v, (i, j)), shape=(ndof, len(free))), free


def basis1(d, t):
    if d == 3:
        return np.array(
            [(1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t**3]
        ).T
    if d not in (1, 2):
        raise ValueError("unsupported map degree")
    return np.array([1 - t, t] if d == 1 else [(1 - t) ** 2, 2 * t * (1 - t), t * t]).T


class Plane:
    def __init__(self, tiles, n, grids=None, degree=2):
        self.degree = degree
        self.tiles = tiles
        self.n = n
        size = 0
        ids = []
        self.ids = ids
        edges = []
        points = []
        uniform = [F(i, n) for i in range(n + 1)]
        self.grids = grids or [(uniform, uniform)] * len(tiles)
        self.edges = edges
        for z, tile in enumerate(tiles):
            p, q, _ = tile["d"]
            net = np.array(tile["net"], dtype=object).reshape(p + 1, q + 1, 3)
            if max(p, q) > degree:
                raise ValueError("map beyond field degree")
            u, v = [np.array(nodes(g, degree), dtype=float) for g in self.grids[z]]
            ids.append(np.arange(size, size + len(u) * len(v)).reshape(len(u), len(v)))
            size += len(u) * len(v)
            points.append(
                np.einsum(
                    "ia,jb,abk->ijk", basis1(p, u), basis1(q, v), net.astype(float)
                )
            )
            for a in [0, 1]:
                for b in [0, -1]:
                    edges.append(
                        Edge(
                            net.take(b, axis=a),
                            ids[z].take(b, axis=a),
                            len(edges),
                            self.grids[z][1 - a],
                            degree,
                        )
                    )
        self.nodes = np.concatenate([a.reshape(-1, 3) for a in points])
        xy = self.nodes[:, :2] / self.nodes[:, 2:]
        self.boundary = []
        rows = []
        partial = 0
        for a, b, ai, bi in pairs(edges):
            a.cover.append(sorted(ai))
            b.cover.append(sorted(bi))
            partial += int(abs(ai[1] - ai[0]) != 1 or abs(bi[1] - bi[0]) != 1)
            cuts = {F(0), F(1)}
            for edge, (left, h) in [(a, ai), (b, bi)]:
                cuts.update(
                    (t - left) / (h - left)
                    for t in edge.grid[1:-1]
                    if min(left, h) < t < max(left, h)
                )
            cuts = sorted(cuts)
            for left, h in zip(cuts, cuts[1:]):
                # Cross products have degree at most twice the field degree.
                for j in range(2 * degree + 1):
                    s = left + (h - left) * F(j, 2 * degree)
                    x, y = [u + (v - u) * s for u, v in [ai, bi]]
                    assert a.at(x) == b.at(y)
                    r = a.field(x)
                    for key, v in b.field(y).items():
                        addto(r, key, -v)
                    rows.append(r)
        for e in edges:
            if not e.cover:
                self.boundary.append(e)
            else:
                end = 0
                for left, h in sorted(e.cover):
                    assert left == end, (left, end, e.index)
                    end = h
                assert end == 1, (e.index, end)
        self.P, self.free = eliminate(rows, size)
        self.xy = xy[self.free]
        self.affine = float(np.max(abs(self.P @ self.xy - xy)))
        assert self.affine < 1e-9
        self.stats = dict(
            spans=len(tiles),
            partial=partial,
            edges=len(self.boundary),
            rank=size - len(self.free),
            masters=len(self.free),
            width=int(max(np.diff(self.P.indptr))),
            affine=self.affine,
        )


if __name__ == "__main__":
    import sys
    import json

    for k in sys.argv[1:]:
        groups = json.load(open(k + ".tiles.json"))
        for n in (1, 2, 4):
            p = Plane(sum(groups, []), n)
            print(k, n, p.stats, flush=True)
