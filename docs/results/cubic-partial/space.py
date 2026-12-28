"""Smooth rational interiors with shared splines on partial edges."""

from functools import lru_cache
from itertools import product
import math
import numpy as np
from scipy.interpolate import BSpline
import column_field as cf


def cells(length, h):
    return max(1, math.ceil(length / h - 1e-9))


@lru_cache(None)
def axis(n):
    k = np.r_[np.zeros(3), np.linspace(0, 1, n + 1), np.ones(3)]
    basis = BSpline(k, np.eye(n + 3), 3)
    g = sum(k[j : j + n + 3] for j in (1, 2, 3)) / 3
    return basis, g, np.linalg.inv(basis(g))


def tensor(a, b):
    return np.einsum("ni,nj->nij", a, b)


def poly(t):
    return cf.shape(np.asarray(t), 3)[0]


def surface(net, u, v):
    return np.einsum("qij,ijd->qd", tensor(poly(u), poly(v)), net)


def xy(h):
    return h[..., :2] / h[..., 2:]


def length(pts):
    return np.linalg.norm(np.diff(pts, axis=0), axis=-1).sum(axis=0).max()


class Registry:
    def __init__(self):
        self.keys = {}
        self.coords = []

    def add(self, key, value):
        k = self.keys.setdefault(key, len(self.keys))
        if k == len(self.coords):
            self.coords.append(value)
        else:
            assert abs(self.coords[k] - value).max() < 1e-8
        return k


class Trace:
    def __init__(self, seg, h, index):
        self.a, self.b = float(seg.a), float(seg.b)
        # Homogeneous samples ordered at 0,1/3,2/3,1 in the common gauge.
        H = np.array([[x * w, y * w, w] for (x, y), w in zip(seg.keys, seg.w)], float)
        self.n = cells(length(xy(poly(np.linspace(0, 1, 9)) @ H)), h)
        self.B, g, inv = axis(self.n)
        net = inv @ poly(g) @ H
        self.w = net[:, 2]
        assert self.w.min() > 0
        reverse = seg.keys[0] > seg.keys[-1]
        key = seg.keys[::-1] if reverse else seg.keys
        self.ids = []
        for i, p in enumerate(xy(net)):
            j = self.n + 2 - i if reverse else i
            tag = (
                ("point", key[0 if j == 0 else -1])
                if j in (0, self.n + 2)
                else ("edge", key, j)
            )
            self.ids.append(index.add(tag, p))

    def apply(self, t):
        x = (t - self.a) / (self.b - self.a)
        return cf.rational([self.B(x), self.B(x, 1) / (self.b - self.a)], self.w)


class Patch:
    def __init__(self, c, h, index):
        self.c = c
        H = c.h.astype(float)
        t = np.linspace(0, 1, 9)
        x, y = np.repeat(t, 3), np.tile([0, 0.5, 1.0], 9)
        self.ns = [
            cells(length(xy(surface(H, u, v)).reshape(9, 3, 2)), h)
            for u, v in [(x, y), (y, x)]
        ]
        (A, u, I), (B, v, J) = map(axis, self.ns)
        self.B = A, B
        self.net = np.einsum("ai,bj,ijd->abd", I @ poly(u), J @ poly(v), H)
        self.W = self.net[:, :, 2]
        assert self.W.min() > 0
        self.edges = {
            k: [Trace(s, h, index) for s in e.segments] for k, e in c.edges.items()
        }
        self.inner = []
        for i, j in product(range(1, len(u) - 1), range(1, len(v) - 1)):
            self.inner.append(
                index.add(("cell", c.pid, c.box, i, j), xy(self.net[i, j]))
            )
        ids = set(self.inner)
        self.breaks = [set(np.linspace(0, 1, n + 1)) for n in self.ns]
        for (d, _), parts in self.edges.items():
            for e in parts:
                ids.update(e.ids)
                self.breaks[1 - d].update(np.linspace(e.a, e.b, e.n + 1))
        self.ids = np.array(sorted(ids))
        self.inner = np.searchsorted(self.ids, self.inner)
        for parts in self.edges.values():
            for e in parts:
                e.ids = np.searchsorted(self.ids, e.ids)
        self.corners = []
        for i, j in product([0, 1], repeat=2):
            p = self.edges[0, i][-j].ids[-j]
            assert p == self.edges[1, j][-i].ids[-i]
            self.corners.append((-i, -j, p))

    def evaluate(self, u, v):
        # Replace each boundary row in the numerator by the physical
        # shared trace times this chart's own edge denominator.
        t = u, v
        b = [a(x) for a, x in zip(self.B, t)]
        d = [a(x, 1) for a, x in zip(self.B, t)]
        T = [tensor(*b), tensor(d[0], b[1]), tensor(b[0], d[1])]
        geo = np.einsum("lqij,ijd->lqd", np.array(T), self.net)
        W = geo[0, :, 2:]
        P = geo[0, :, :2] / W
        jac = (geo[1:, :, :2] - P * geo[1:, :, 2:]) / W
        det = np.linalg.det(jac.transpose(1, 0, 2))
        assert det.min() > 0 and W.min() > 0
        F = np.zeros((3, len(u), len(self.ids)))
        for out, a in zip(F, T):
            out[:, self.inner] = (a[:, 1:-1, 1:-1] * self.W[1:-1, 1:-1]).reshape(
                len(u), -1
            )
            for i, j, k in self.corners:
                out[:, k] -= a[:, i, j] * self.W[i, j]
        for (r, side), parts in self.edges.items():
            s = 1 - r
            w = np.take(self.W, -side, axis=r)
            lift = b[r][:, -side] * (b[s] @ w)
            normal = d[r][:, -side] * (b[s] @ w)
            along = b[r][:, -side] * (d[s] @ w)
            for e in parts:
                sel = np.flatnonzero(
                    (t[s] >= e.a) & ((t[s] < e.b) | ((e.b == 1) & (t[s] == 1)))
                )
                if not len(sel):
                    continue
                a, da = e.apply(t[s][sel])
                ij = np.ix_(sel, e.ids)
                F[0][ij] += lift[sel, None] * a
                F[1 + r][ij] += normal[sel, None] * a
                F[1 + s][ij] += along[sel, None] * a + lift[sel, None] * da
        F[0] /= W
        F[1:] = (F[1:] - geo[1:, :, 2:] * F[0]) / W
        deriv = np.linalg.inv(jac.transpose(1, 0, 2)) @ F[1:].transpose(1, 0, 2)
        return P, det, (deriv[:, 0], deriv[:, 1], F[0])


def plan(body, h):
    spans = [c for p in body["parents"] for c in cf.cells(p, 3, math.inf)]
    traces = cf.Traces(body, spans, 3)
    index = Registry()
    patches = {c: Patch(c, h, index) for c in spans}
    return traces, patches, np.array(index.coords)
