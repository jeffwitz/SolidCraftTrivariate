"""Conforming open-span THB extraction on oriented, unstructured macro hexes."""

from collections import Counter
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline

from cross_archive import cells
from facecheck import kind

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "docs/results/recipe-cross-web"
CORNERS = np.array(list(product(range(2), repeat=3)))
SLOTS = [(a, i) for a in range(3) for i in [0, 1]]


def face(m, side):
    a, i = side
    return m.take(-i, axis=a)


def orient(m, k):
    # Of the eight symmetries of a square, take the one matching its vertices.
    if k & 4:
        m = m.swapaxes(0, 1)
    if k & 2:
        m = m[::-1]
    return m[:, ::-1] if k & 1 else m


def load():
    record = json.loads((DATA / "report.json").read_text())["after"]
    return Mesh(c for c, _ in cells(DATA / "after.jsonl.gz", record["sha256"]))


class Mesh:
    def __init__(self, blocks):
        vv = {}
        self.nets = []
        self.tags = []
        self.keys = []
        corners = []
        for c in blocks:
            h = c.net[
                :: len(c.net) - 1, :: c.net.shape[1] - 1, :: c.net.shape[2] - 1
            ].reshape(8, 4)
            ids = [vv.setdefault(tuple(x[:3] / x[3]), len(vv)) for x in h]
            assert len(set(ids)) == 8
            corners.append(ids)
            self.nets.append(c.net.astype(float))
            self.keys.append(c.key)
            self.tags.append({k: kind(t) for k, t in c.boundary.items()})
        self.x = np.array(list(vv), float)
        self.corners = np.array(corners, dtype=np.int32).reshape(-1, 2, 2, 2)
        self.pairs = []
        self.fixed = set()
        self.neighbours = [set() for _ in vv]
        self._faces()
        self.stencil = [self._gradient(v) for v in range(len(vv))]
        self.star, self.owners = incidence(self.corners)

    def _faces(self):
        pending = {}
        external = set()
        for e, c in enumerate(self.corners):
            for k in range(3):
                for i, j in zip(c.take(0, k).flat, c.take(1, k).flat):
                    self.neighbours[i].add(j)
                    self.neighbours[j].add(i)
            for side in SLOTS:
                a = face(c, side)
                key = tuple(sorted(a.flat))
                if side in self.tags[e]:
                    assert key not in external
                    external.add(key)
                    if self.tags[e][side] == "base":
                        self.fixed.update(key)
                elif key not in pending:
                    pending[key] = e, side, a
                else:
                    f, t, b = pending.pop(key)
                    k = next(i for i in range(8) if np.array_equal(a, orient(b, i)))
                    self.pairs.append((e, side, f, t, k))
        assert not pending and len(external) + 2 * len(self.pairs) == 6 * len(self.nets)

    def _gradient(self, v):
        clamp = v in self.fixed
        rows = sorted(self.neighbours[v] & self.fixed if clamp else self.neighbours[v])
        d = self.x[rows] - self.x[v]
        h = np.linalg.norm(d, axis=1)
        u = d / h[:, None]
        assert np.linalg.matrix_rank(u) == (2 if clamp else 3)
        a = np.linalg.pinv(u) / h
        if clamp:
            # Recover normal variation *after* fixing the tangential fit.
            # The clamped plane may be normal to any coordinate axis. Its
            # tangential fit uses clamped neighbours only. Never project an
            # oblique plane onto a coordinate plane by a tolerance test.
            axes = np.flatnonzero(~np.any(u, axis=0))
            if len(axes) != 1:
                raise ValueError("An axis-aligned clamp is required")
            axis = axes[0]
            tangent = np.arange(3) != axis
            other = sorted(self.neighbours[v] - self.fixed)
            b = self.x[other] - self.x[v]
            z = b[:, axis]
            assert z @ z > 0
            normal = z / (z @ z)
            a[axis] = -normal @ b[:, tangent] @ a[tangent]
            a = np.column_stack((a, np.outer(np.eye(3)[axis], normal)))
            rows += other
        return [v] + rows, np.column_stack((-a.sum(1), a))


def incidence(corners):
    # One topological entity for each vertex, edge, face and cell.
    lookup = {}
    ix = []
    for c in corners.reshape(-1, 8):
        keys = [tuple(sorted(c[a])) for a in masks(0)]
        ix.append([lookup.setdefault(k, len(lookup)) for k in keys])
    return np.array(ix), list(lookup)


@lru_cache(None)
def masks(level):
    n = 2**level + 1
    p = np.array(list(product(range(n + 1), repeat=3)))
    return np.where(CORNERS[None], p[:, None], n - p[:, None]).prod(-1) > 0


@lru_cache(None)
def groups(lev):
    n = 2**lev + 1
    p = np.array(list(product(range(n + 1), repeat=3)))
    m = np.where(CORNERS[None], p[:, None], n - p[:, None]).prod(-1)
    j = np.where(p == 0, 0, np.where(p == n, 2, 1)) @ [9, 3, 1]
    return j, [np.flatnonzero(r) for r in m], m


def line(n):
    return BSpline(
        np.r_[0.0, 0.0, np.linspace(0, 1, n + 1), 1.0, 1.0], np.eye(n + 2), 2
    )


def kron(a, b, c):
    return np.kron(np.kron(a, b), c)


@lru_cache(None)
def refine(level):
    n = 2**level
    spline = line(n)
    for x in (np.arange(n) + 0.5) / n:
        spline = spline.insert_knot(x)
    a = spline.c
    return kron(a, a, a)


@lru_cache(None)
def extraction(level):
    # Triple open endpoints. Double each simple interior knot for C0 readout.
    n = 2**level
    b = line(n)
    for x in np.arange(1, n) / n:
        b = b.insert_knot(x)
    for_matrix = b.c
    return tuple(for_matrix[2 * i : 2 * i + 3] for i in range(n))


@lru_cache(None)
def tensor_extract(level, sub):
    m = kron(*(extraction(level)[i] for i in sub))
    j = np.flatnonzero(m.any(0))
    return j, m[:, j]


def active_key(vertices, ix, m):
    # Products of integer corner weights encode edge/face permutations,
    # not geometric positions. No coordinate matching or tolerance.
    return tuple(sorted((int(vertices[i]), int(m[i])) for i in ix))


class Space:
    def __init__(self, mesh, levels):
        self.mesh = mesh
        self.levels = np.asarray(levels, int)
        assert self.levels.shape == (len(mesh.nets),) and self.levels.min() >= 0
        depth = np.full(len(mesh.owners), self.levels.max(), int)
        np.minimum.at(depth, mesh.star.ravel(), np.repeat(self.levels, 27))
        self.entity = depth[mesh.star]
        self.maps = []
        self.fixed = set()
        self.counts = Counter()
        self.keys = {}
        self.truncated = 0
        for e in range(len(mesh.nets)):
            self.maps.append(self._trunc(e))
        self.n = len(self.keys) + len(mesh.x)
        self.free = np.ones(self.n, bool)
        self.free[list(self.fixed)] = False
        self.nfree = 3 * int(self.free.sum())
        self.spans = sum(8 ** int(k) for k in self.levels)
        self.check_traces()

    def _trunc(self, e):
        vertices = self.mesh.corners[e].ravel()
        ids = []
        t = None
        for lev in range(self.levels[e] + 1):
            group, corner, weights = groups(lev)
            d = self.entity[e, group]
            new = np.flatnonzero(d == lev)
            if lev:
                t = refine(lev - 1) @ t
                self.truncated += int(np.count_nonzero(t[d >= lev]))
                t[d >= lev] = 0
            else:
                t = np.zeros((len(d), 0))
            t = np.hstack((t, np.eye(len(d))[:, new]))
            for k in new:
                if len(corner[k]) == 1:
                    i = vertices[corner[k][0]]
                else:
                    key = active_key(vertices, corner[k], weights[k])
                    i = self.keys.setdefault(key, len(self.mesh.x) + len(self.keys))
                ids.append(i)
        assert t.min() >= 0 and np.all(t.sum(1) == 1) and np.all(t.max(0) > 0)
        assert len(set(ids)) == len(ids)
        ids = np.asarray(ids, dtype=np.int32)
        r = t.reshape(*([2 ** self.levels[e] + 2] * 3), -1)
        for side, tag in self.mesh.tags[e].items():
            if tag == "base":
                self.fixed.update(ids[face(r, side).any(axis=(0, 1))])
        self.counts[int(self.levels[e])] += 1
        return ids, t

    def trace(self, e, s, lev, k=0):
        ids, t = self.maps[e]
        for i in range(self.levels[e], lev):
            t = refine(i) @ t
        r = t.reshape(*([2**lev + 2] * 3), -1)
        a = orient(face(r, s), k)
        ix = np.flatnonzero(a.any(axis=(0, 1)))
        ix = ix[ids[ix].argsort()]
        return ids[ix], a[:, :, ix]

    def check_traces(self):
        for e, s, f, t, k in self.mesh.pairs:
            lev = max(self.levels[e], self.levels[f])
            left = self.trace(e, s, lev)
            right = self.trace(f, t, lev, k)
            assert all(np.array_equal(a, b) for a, b in zip(left, right)), (e, f)

    def spans_of(self, e):
        ids, t = self.maps[e]
        level = int(self.levels[e])
        for sub in product(range(2**level), repeat=3):
            j, a = tensor_extract(level, sub)
            sel = np.flatnonzero(t[j].any(0))
            yield sub, ids[sel], a @ t[j][:, sel]


def marks(mesh):
    return np.array(
        [
            bool({"through", "lateral", "bevel", "floor"} & set(t.values()))
            for t in mesh.tags
        ],
        int,
    )
