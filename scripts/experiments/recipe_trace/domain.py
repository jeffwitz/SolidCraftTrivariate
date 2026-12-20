"""L0 nodal change of coordinates on the two audited partitions."""

from collections import defaultdict, Counter
from functools import lru_cache
from itertools import product
import numpy as np
from src.exact.bernstein import Q, interpolation, elevate, value
from cross_archive import cells, FIXTURE
from profiles import read
from layout import sections
from floor_partition import Floor, compare_boundary
from floor_quality import candidate
from facecheck import kind
from space import DATA
from rim_geometry import DIGEST
from rim_elements import shapes
from maps import array


@lru_cache(None)
def reference(prism):
    if prism:
        v = np.array([(u, v, z) for u, v in ((0, 0), (1, 0), (0, 1)) for z in (0, 1)])
        faces = [[0, 2, 3, 1], [0, 4, 5, 1], [2, 4, 5, 3], [0, 2, 4], [1, 3, 5]]
        sites = np.array(
            [
                (u, w, z)
                for u, w in ((0, 0), (1, 0), (0, 1), (0.5, 0), (0, 0.5), (0.5, 0.5))
                for z in (0, 0.5, 1)
            ]
        )
    else:
        v = np.array(list(product((0, 1), repeat=3)))
        faces = [
            np.where(v[:, a] == i)[0][[0, 2, 3, 1]].tolist()
            for a, i in product(range(3), range(2))
        ]
        sites = np.array(list(product((0, 0.5, 1), repeat=3)))
    b, h = polys(prism, sites)
    t = np.linalg.inv(b[0])
    if not np.array_equal(b[0] @ t, np.eye(len(t))) or not np.array_equal(
        8 * t, np.rint(8 * t)
    ):
        raise ValueError("not an exact dyadic transformation")
    return v, faces, sites, t, [np.flatnonzero(r) for r in h[0]]


def polys(prism, x):
    if not prism:
        return array((2, 2, 2), x), array((1, 1, 1), x)
    b, h = shapes(x, None)
    return b, h[:, :, [0, 3, 1, 4, 2, 5]]


def embed(prism, side, uv):
    v, faces, *_ = reference(prism)
    a, b, c = v[np.asarray(faces[side])[[0, 1, -1]]]
    return a + uv @ np.vstack([b - a, c - a])


def tri_surface(panel):
    # Polynomial extension to a square for evaluation only (never integrate
    # the extra half). Recover its tensor coefficients by exact interpolation.
    a = panel.a
    n = len(a) - 1
    delta = a - elevate(a[[0, -1]], n)
    lead = np.diff(delta, n=n, axis=0)[0]

    def xy(i, j):
        u, v = Q(i, n), Q(j, n)
        off = lead * u**n if v == 1 else (1 - v) ** n * value(delta, u / (1 - v))
        return a[0] + u * (a[-1] - a[0]) + v * (panel.b - a[0]) + off

    samples = np.array([[xy(i, j) for j in range(n + 1)] for i in range(n + 1)])
    m = interpolation(n)
    return np.stack([m @ samples[:, :, k] @ m.T for k in range(2)], axis=2)


def replacement(f):
    panels, _ = candidate(f, "A")
    compare_boundary(f.outer, panels)
    for i, p in enumerate(panels):
        sheet = tri_surface(p) if p.tri else np.stack((p.a, p.b), axis=1)
        for k, (lo, hi) in enumerate(zip(f.levels, f.levels[1:])):
            h = np.full((*sheet.shape[:2], 2, 4), Q(1), object)
            h[:, :, :, 0] = sheet[:, :, 0, None]
            h[:, :, :, 2] = sheet[:, :, 1, None]
            h[:, :, :, 1] = [hi, lo]  # (x,z,-y) right-handed
            ends = {}
            if lo == f.levels[0]:
                ends[4 if p.tri else 5] = "floor"
            if hi == f.levels[-1]:
                ends[3 if p.tri else 4] = "back"
            yield ("fill", i, k), h, p.tri, ends, True


def records(which, src):
    plug = {
        ("grid", i, j, k)
        for i, (_, _, ys, zs) in enumerate(sections(src))
        for j, y in enumerate(ys)
        for k, z in enumerate(zs)
        if y.zone in ("rear", "rim1") and z.zone == "plug"
    }
    found = set()
    for cell, _ in cells(DATA / "after.jsonl.gz", DIGEST):
        interior = cell.key in plug
        if interior:
            found.add(cell.key)
            if which == "A":
                continue
        yield (
            cell.key,
            cell.net,
            False,
            {2 * a + i: kind(t) for (a, i), t in cell.boundary.items()},
            interior,
        )
    if found != plug:
        raise ValueError("incomplete plug")
    if which == "A":
        yield from replacement(Floor(src))
    elif which != "H":
        raise ValueError("unknown layout")


class Cell:
    def __init__(self, index, record, vertices, dofs, adj):
        self.index = index
        self.key, self.net, self.prism, self.tags, self.plug = record
        v, self.faces, _, _, supports = reference(self.prism)
        self.v = []
        for i, j, k in v:
            h = self.net[-i, -j, -k]
            self.v.append(vertices.setdefault(tuple(h[:3] / h[3]), len(vertices)))
        self.v = np.array(self.v)
        self.ids = []
        for support in supports:
            key = tuple(sorted(map(int, self.v[support])))
            self.ids.append(dofs.setdefault(key, len(dofs)))
            if len(key) == 2:
                i, j = key
                adj[i].add(j)
                adj[j].add(i)
        self.ids = np.asarray(self.ids, dtype=int)
        if len(set(self.ids)) != len(self.ids):
            raise ValueError("collapsed cell")

    def sides(self):
        # Use the same intrinsic origin and edge order on each opposite side.
        for s, indices in enumerate(self.faces):
            corners = self.v[indices]
            v = reference(self.prism)[0][indices]
            a = int(corners.argmin())
            sign = 1 if corners[(a + 1) % len(v)] < corners[a - 1] else -1
            order = (a + sign * np.arange(len(v))) % len(v)
            yield s, tuple(map(int, corners[order])), v[order]


class Mesh:
    def __init__(self, source):
        vertices = {}
        dofs = {}
        adj = defaultdict(set)
        self.cells = [Cell(i, r, vertices, dofs, adj) for i, r in enumerate(source)]
        self.xyz = np.array(list(vertices), object)
        self.n = len(dofs)
        self.vertex = np.array([dofs[i,] for i in range(len(vertices))])
        self.adj = adj
        self.plane = defaultdict(set)
        self.essential = defaultdict(set)
        self.internal = []
        self.external = []
        pending = {}
        closed = set()
        for cell in self.cells:
            for side, key, poly in cell.sides():
                face = (cell, side, poly)
                if key in closed:
                    raise ValueError("nonmanifold")
                if side in cell.tags:
                    if key in pending:
                        raise ValueError("tagged internal")
                    closed.add(key)
                    self.external.append(face)
                    tag = cell.tags[side]
                    if tag in ("base", "top"):
                        for i, j in zip(key, key[1:] + key[:1]):
                            self.plane[i].add(j)
                            self.plane[j].add(i)
                        self.essential[tag].update(
                            cell.ids[k]
                            for k, S in enumerate(reference(cell.prism)[4])
                            if set(cell.v[S]) <= set(key)
                        )
                elif key in pending:
                    self.internal.append((pending.pop(key), face))
                    closed.add(key)
                else:
                    pending[key] = face
        if pending or self.essential["base"] & self.essential["top"]:
            raise ValueError("open shell or competing masks")
        self.base = dict(
            components=3 * self.n,
            clamped=3 * len(self.essential["base"]),
            travel=len(self.essential["top"]),
            cells=len(self.cells),
            prisms=sum(c.prism for c in self.cells),
            faces=len(self.internal),
            exterior=Counter(e.tags[s] for e, s, _ in self.external),
        )

    @classmethod
    def load(cls, which):
        return cls(records(which, read(FIXTURE)))
