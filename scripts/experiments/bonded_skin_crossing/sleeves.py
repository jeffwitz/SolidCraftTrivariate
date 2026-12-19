"""Sketch walls to common spline offset, with a radial C0 material knot."""

import numpy as np
from scipy import sparse as sp
from bands import Band, ClearTurn, outer, combine, section_forms
from turn_sector import Turn
from space import basis
from skin import design, require, CORE, SKIN, NU, extrema


class Sleeve(Band):
    def __init__(self, d, clear):
        super().__init__(d, clear)
        t = ClearTurn(d) if clear else Turn(d)
        _, b, curves = design()
        self.lines = []
        for c, a, z in t.sides:
            index = t.d.side.index(c)
            self.lines.append((d.side[index], curves[index], a, z))
        self.r = basis([0.5] * 3)
        self.nr = len(self.r.c) - 2
        self.end = 1.0
        self.shape = (len(self.active), self.nr, self.shape[-1])
        self.n = int(np.prod(self.shape))
        # Enclosure only for candidate search. Reject competing through skin.
        a, r = np.mgrid[0:1:1025j, 0:1:2j].reshape(2, -1)
        self.net = self.plane(a, r, True)[0]
        if clear:
            require(self.net[:, 0].min() > extrema(b)[1][0], "through overlap")
        else:
            require(self.y1 < extrema(b, 1)[0][0], "through depth")

    def plane(self, x, r, geom=False):
        p = np.empty((len(x), 2))
        J = np.empty((len(x), 2, 2))
        for j, (c, o, a, b) in enumerate(self.lines):
            mask = (x < 0.5) if j else (x >= 0.5)
            t = a + (b - a) * (2 - j - 2 * x[mask])
            s = 2 * r[mask, None]
            p[mask] = (1 - s) * c(t) + s * o(t)
            J[mask, 0] = -2 * (b - a) * ((1 - s) * c(t, 1) + s * o(t, 1))
            J[mask, 1] = 2 * (o(t) - c(t))
        if geom:
            return p, J
        det = -np.linalg.det(J)
        require(det.min() > 0, "inverted sleeve")
        u = self.u(x)[:, self.active]
        v = self.r(r)[:, : self.nr]
        du = self.u(x, 1)[:, self.active]
        dv = self.r(r, 1)[:, : self.nr]
        grads = np.linalg.inv(J) @ np.stack([outer(du, v), outer(u, dv)], axis=1)
        return p, det, [outer(u, v), grads[:, 0], grads[:, 1]]


def assemble(d, s, q):
    cols = []
    blocks = []
    for clear in (False, True):
        b = Sleeve(d, clear)
        A, C = section_forms(b, s, q, weight=lambda a, r: np.where(r < 0.5, SKIN, CORE))
        mat = dict(young_mpa=1.0, poisson=NU)
        cols.append(combine(b, s, A, mat, True))
        blocks.append(combine(b, s, C, mat, False))
    C = sp.block_diag(blocks, format="csr")
    return sp.hstack(cols, format="csr"), (C + C.T) * 0.5
