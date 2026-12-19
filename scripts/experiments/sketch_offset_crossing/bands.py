"""Compact fitted splines in two sketch-normal collars, coupled by volume work."""

from dataclasses import replace
import numpy as np
from scipy.interpolate import BSpline
from scipy.optimize import brentq
from scipy import sparse as sp
from material_intervals import require, quad, extrema
from space import basis, interior, section, angular
from turn_sector import Turn, normal, intervals
from bulk import tensor_blocks, make_blocks


class ClearTurn(Turn):
    """Half-turn of the lateral sketch about the local depth axis."""

    def __init__(self, d):
        self.d = replace(d, side=[BSpline(c.t, -c.c, 3) for c in d.side])
        x, i, t = extrema(self.d.side)[0]
        arc = self.d.side[i]
        prev = self.d.side[i - 1]
        self.tip = arc(t)
        self.t = t
        edge = -extrema(d.bore)[1][0]
        self.stop = x + 0.8 * (min(edge, arc(1.0)[0], prev(0.0)[0]) - x)
        self.guard = 0.7 * (x + d.box[0, 1])
        self.radius = self.stop - x + self.guard
        require(
            x < arc(0.0)[0] < self.stop < edge and self.guard > 2 * d.bevel,
            "no clear turn",
        )
        a = brentq(lambda p: prev(p)[0] - self.stop, 0.0, 1.0)
        b = brentq(lambda p: arc(p)[0] - self.stop, t, 1.0)
        self.sides = [(prev, a, 1.0), (arc, 0.0, b)]
        self.center = np.array([self.stop, self.tip[1]])
        self.bottom, self.top = -d.box[2, 1] + d.radius, -d.box[2, 0]
        self.join = normal(prev(1.0, 1)) + normal(arc(0.0, 1))
        self.join /= np.linalg.norm(self.join)
        require(
            all(
                left >= self.stop
                for c, _, _, left, _ in intervals(self.d.side)
                if c is not prev and c is not arc
            ),
            "additional branch",
        )


def outer(a, b):
    return (a[:, :, None] * b[:, None, :]).reshape(len(a), -1)


class Band:
    def __init__(self, d, clear):
        turn = ClearTurn(d) if clear else Turn(d)
        self.y0 = d.bevel
        self.y1 = d.depth if clear else min(c.c[:, 1].min() for c in d.bore)
        self.u = basis(sorted([*interior(32), 0.5, 0.5]))
        self.r = basis(interior(8))
        net, _ = section(turn, self.u, self.r, 1.0)
        E, keep = angular(turn, self.u, self.r)
        self.net = (E @ net.reshape(-1, 2)[keep]) * (-1 if clear else 1)
        if clear:
            require(self.net[:, 0].min() > extrema(d.bore)[1][0], "bore clips arm")
        else:
            require(self.net[:, 0].max() < extrema(d.bore)[1][0], "arms overlap")
        n = int(np.ceil((self.y1 - self.y0) / 3))
        self.y = basis(interior(n))
        k = len(self.u.c) // 2
        self.active = np.r_[2 : k - 1, k + 2 : len(self.u.c) - 2]
        self.nr = 4
        self.end = self.r.t[self.nr + 3]
        self.shape = (len(self.active), self.nr, n - 1)
        self.n = int(np.prod(self.shape))

    def plane(self, x, r, geom=False):
        u, v = self.u(x), self.r(r)
        du, dv = self.u(x, 1), self.r(r, 1)
        J = np.stack([outer(du, v) @ self.net, outer(u, dv) @ self.net], axis=1)
        p = outer(u, v) @ self.net
        if geom:
            return p, J
        det = -np.linalg.det(J)
        require(det.min() > 0, "fold")
        a = self.active
        u = u[:, a]
        du = du[:, a]
        v = v[:, : self.nr]
        dv = dv[:, : self.nr]
        grads = np.linalg.inv(J) @ np.stack([outer(du, v), outer(u, dv)], axis=1)
        return p, det, [outer(u, v), grads[:, 0], grads[:, 1]]

    def depth(self, y, i):
        h = self.y1 - self.y0
        return self.y(np.clip((y - self.y0) / h, 0, 1), i)[:, 2:-2] / h**i


def section_forms(b, s, q, weight=None):
    X, Z = s[0], s[2]
    a, w = quad(b.u.t, 2 * q)
    r, v = quad(b.r.t[b.r.t <= b.end], 2 * q)
    W = np.outer(w, v).ravel()
    cross = np.zeros((len(X.c) * len(Z.c), len(b.active) * b.nr, 3, 3))
    local = np.zeros((cross.shape[1], cross.shape[1], 3, 3))
    ab = np.stack(np.meshgrid(a, r, indexing="ij"), axis=-1).reshape(-1, 2)
    for i in range(0, len(ab), 1024):
        chunk = slice(i, i + 1024)
        p, det, T = b.plane(*ab[chunk].T)
        if weight is not None:
            det = det * weight(*ab[chunk].T)
        x, z = p.T
        B = [
            sp.csr_matrix(outer(X(x, order), Z(z, m)))
            for order, m in [(0, 0), (1, 0), (0, 1)]
        ]
        for k, t in enumerate(T):
            wt = (det * W[chunk])[:, None] * t
            for j in range(3):
                cross[:, :, j, k] += B[j].T @ wt
                local[:, :, j, k] += T[j].T @ wt
    return cross, local


def combine(b, s, plane, mat, cross):
    Y = s[1]
    t = Y.t[(Y.t > b.y0) & (Y.t < b.y1)]
    y, w = quad(np.r_[t, b.y0 + (b.y1 - b.y0) * b.y.t], 4)
    B = [b.depth(y, i) for i in (0, 1)]
    A = [Y(y, i) for i in (0, 1)] if cross else B
    line = np.stack(
        [[a.T @ (w[:, None] * c) for c in B] for a in A], axis=-1
    ).transpose(1, 2, 3, 0)
    i, j = np.where(np.any(plane != 0, axis=(2, 3)))
    k, idx = np.where(np.any(line != 0, axis=(2, 3)))
    row = i[:, None] * line.shape[0] + k
    if cross:
        nx, ny, nz = [len(m.c) for m in s]
        row = ((i // nz)[:, None] * ny + k) * nz + (i % nz)[:, None]
    col = j[:, None] * line.shape[1] + idx
    G = np.empty((row.size, 3, 3))
    for u, v in np.ndindex(3, 3):
        G[:, u, v] = np.outer(
            plane[i, j, (1, 0, 2)[u], (1, 0, 2)[v]],
            line[k, idx, int(u == 1), int(v == 1)],
        ).ravel()
    return make_blocks(
        row.ravel(),
        col.ravel(),
        tensor_blocks(G, mat),
        plane.shape[0] * line.shape[0],
        b.n,
    )


def assemble(d, s, mat, q):
    cols = []
    blocks = []
    for clear in (False, True):
        b = Band(d, clear)
        A, C = section_forms(b, s, q)
        cols.append(combine(b, s, A, mat, True))
        blocks.append(combine(b, s, C, mat, False))
        print("arm", clear, b.shape, b.y1, flush=True)
    C = sp.block_diag(blocks, format="csr")
    return sp.hstack(cols, format="csr"), (C + C.T) * 0.5
