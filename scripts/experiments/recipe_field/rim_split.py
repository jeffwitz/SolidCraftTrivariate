"""Preserve both piecewise leg traces on four affine subtriangles per meridian."""

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from rim_elements import geometry
from rim_space import Mixed, sectors, retain_stencils, trace_panel
from travel import setup, target
from maps import affine_control
from imposed import prescribed


# O, S, T, B, C, D. Local node order is vertices, then 01, 02, 12.
FAN = ((0, 3, 4), (3, 1, 5), (4, 5, 2), (3, 5, 4))
PAIRS = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))


def partition(sec):
    breaks = []
    for leg in [1, 2]:
        (a, b), (c, d) = sorted(
            (p.min(), p.max()) for _, _, j, p, _ in sec.panels if j == leg
        )
        if not a == 0 < b == c < d == 1:
            raise ValueError("incompatible leg intervals")
        breaks.append(b)
    pts = np.array(
        [
            (0.0, 0.0),
            (1.0, 0.0),
            (0.0, 1.0),
            (breaks[0], 0.0),
            (0.0, breaks[1]),
            (0.5, 0.5),
        ]
    )
    return pts


@dataclass
class Child:
    parent: object
    tri: tuple
    ids: np.ndarray

    def __post_init__(self):
        self.signs = self.parent.signs
        self.tapered = self.parent.tapered
        p = self.parent.vertices[list(self.tri)]
        self.origin = np.r_[p[0], 0.0]
        self.d = np.eye(3)
        self.d[:2, :2] = (p[1:] - p[0]).T
        if np.linalg.det(self.d) <= 0:
            raise ValueError("inverted triangle")

    def local(self, x):
        return (x - self.origin) @ np.linalg.inv(self.d.T)

    def chart(self, x):
        y, j = geometry(self.parent.xyz, self.origin + x @ self.d.T)
        return y, j @ self.d

    def affine(self):
        # Along the sweep each physical map remains linear. Quadratic
        # interpolation in the triangle coincides on every shared edge.
        pts = np.array([(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)])
        x = np.array(
            [(*((pts[i] + pts[j]) / 2), t) for i, j in PAIRS for t in (0.0, 0.5, 1.0)]
        )
        h = self.chart(x)[0].reshape(6, 3, 3)
        for k, (i, j) in enumerate(PAIRS[3:], 3):
            h[k] = 2 * h[k] - (h[i] + h[j]) / 2
        return h.reshape(18, 3)


def assign(s, parents):
    master = {}
    traces = {}
    children = []
    end = {}
    for i, sec in enumerate(parents):
        sec.vertices = partition(sec)
        for row in sec.ends:
            if not np.array_equal(
                end.setdefault(tuple(row), sec.vertices), sec.vertices
            ):
                raise ValueError("nonmatching stations")

        def node(a, b, k):
            station = ("station", tuple(sec.ends[k // 2])) if k != 1 else ("cell", i)
            return master.setdefault((station, min(a, b), max(a, b)), len(master))

        sec.children = []
        for tri in FAN:
            ids = [node(tri[a], tri[b], k) for a, b in PAIRS for k in range(3)]
            child = Child(sec, tri, np.array(ids, np.int32))
            sec.children.append(child)
            children.append(child)
        for e, side, leg, p, t in sec.panels:
            a, b = (0, leg + 2) if p.min() == 0 else (leg + 2, leg)
            local = np.array(
                [node(v, w, k) for v, w in [(a, a), (a, b), (b, b)] for k in range(3)]
            )
            grid = (p - p.min()) / (p.max() - p.min())
            orientation = (
                trace_panel(leg, grid, t)
                .reshape(9, 6, 3)[:, [0, leg + 2, leg]]
                .reshape(9, 9)
            )
            ix, mat = s.trace(e, side, 0)
            mask = mat.reshape(9, 9).T @ orientation
            if not np.array_equal(mask @ mask.T, np.eye(9)) or not np.all(
                mask.sum(1) == 1
            ):
                raise ValueError("not full piecewise trace")
            for key, col in zip(ix, local[mask.argmax(1)], strict=True):
                if traces.setdefault(key, col) != col:
                    raise ValueError("incompatible shared edge")
    if len(set(traces.values())) != len(traces):
        raise ValueError("lost independent leg modes")
    return children, len(master), traces


class Split:
    def __init__(self):
        s, patch = setup(False)
        self.s, self.patch = s, patch
        self.parents = list(sectors(s))
        self.removed = {e for sec in self.parents for e in sec.old}
        used = np.zeros(s.n, bool)
        for e, (ids, _) in enumerate(s.maps):
            if e not in self.removed:
                used[ids] = True
        retain_stencils(s, self.removed, used)
        self.sectors, self.master, trace = assign(s, self.parents)
        ix = np.flatnonzero(used)
        new = self.master
        cols = []
        for i in ix:
            if i not in trace:
                trace[i] = new
                new += 1
            cols.append(trace[i])
        self.n = new
        self.matrix = sparse.csr_matrix(
            (np.ones(len(ix)), (ix, cols)), shape=(s.n, new)
        )
        self.free = np.ones(new, bool)
        self.free[cols] = s.free[ix]
        self.nfree = 3 * int(self.free.sum())
        old, mask = prescribed(s, patch, {2: target()["d"]})
        self.lift = self.matrix.T @ old
        self.mask = (self.matrix.T @ mask) > 0
        np.testing.assert_array_equal(self.matrix @ self.lift, old)
        if not self.mask.sum() == mask.sum() or self.nfree > s.nfree:
            raise ValueError("unexpected dimension")
        source = affine_control(s)
        self.affine = self.matrix.T @ source
        Mixed.gradients(self)
        np.testing.assert_allclose(
            (self.matrix @ self.affine)[ix], source[ix], rtol=0, atol=1.0e-10
        )
