"""Cartesian cardinal cubics inside exactly the frozen fitted envelopes."""

import numpy as np
from scipy.interpolate import BSpline
from bands import Band
from material_intervals import quad, require

CUBIC = BSpline.basis_element(np.arange(-2, 3), extrapolate=False)


def stencil(p, pitch):
    scaled = p / pitch
    ij = np.floor(scaled).astype(int)[:, :, None] + np.arange(-1, 3)
    t = scaled[:, :, None] - ij
    x, z = np.nan_to_num(CUBIC(t)).transpose(1, 0, 2)
    dx, dz = np.nan_to_num(CUBIC(t, 1)).transpose(1, 0, 2) / pitch
    return ij, [(a[:, :, None] * b[:, None, :]) for a, b in ((x, z), (dx, z), (x, dz))]


class Lattice:
    def __init__(self, p, weights, count, net):
        self.pitch = np.sqrt(weights.sum() / count)
        ij, values = stencil(p, self.pitch)
        # Enclose the guide net; pad for the small extrapolation and stencil.
        self.lo = np.floor(net.min(axis=0) / self.pitch).astype(int) - 4
        shape = np.ceil(net.max(axis=0) / self.pitch).astype(int) + 5 - self.lo
        mass = np.zeros(shape)
        np.add.at(mass, self.indices(ij), weights[:, None, None] * values[0])
        ids = np.argsort(-mass.ravel(), kind="stable")[:count]
        require(len(ids) == count and mass.ravel()[ids].min() > 0, "not enough centres")
        centres = np.stack(np.unravel_index(np.sort(ids), shape), axis=-1)
        grid = np.indices(shape).transpose(1, 2, 0)
        self.owner = np.sum((grid[:, :, None, :] - centres) ** 2, axis=-1).argmin(
            axis=2
        )
        self.centres = centres + self.lo

    def indices(self, ij):
        local = ij - self.lo[None, :, None]
        require(local.min() >= 0, "outside lattice")
        return local[:, 0, :, None], local[:, 1, None, :]

    def evaluate(self, p):
        ij, values = stencil(p, self.pitch)
        owner = self.owner[self.indices(ij)]
        n = len(self.centres)
        idx = (owner + n * np.arange(len(p))[:, None, None]).ravel()
        return [
            np.bincount(idx, v.ravel(), minlength=len(p) * n).reshape(-1, n)
            for v in values
        ]


class Cartesian(Band):
    def __init__(self, d, clear):
        super().__init__(d, clear)
        self.count = len(self.active) * self.nr // 2
        self.error = 0.0
        self.halves = []
        u, w = quad(self.u.t, 4)
        r, v = quad(self.r.t[self.r.t <= self.end], 4)
        for half in (u < 0.5, u > 0.5):
            uv = np.meshgrid(u[half], r, indexing="ij")
            p, j = super().plane(*(a.ravel() for a in uv), geom=True)
            weights = -np.linalg.det(j) * np.outer(w[half], v).ravel()
            require(weights.min() > 0, "bad design rule")
            self.halves.append(Lattice(p, weights, self.count, self.net))

    def plane(self, x, r, geom=False):
        if geom:
            return super().plane(x, r, True)
        p, det, ref = super().plane(x, r)
        out = [np.zeros_like(a) for a in ref]
        for i, mask in enumerate((x < 0.5, x >= 0.5)):
            if not mask.any():
                continue
            sl = slice(i * self.count, (i + 1) * self.count)
            w, wx, wz = [a[mask, sl].sum(axis=1, keepdims=True) for a in ref]
            c, cx, cz = self.halves[i].evaluate(p[mask])
            out[0][mask, sl] = w * c
            out[1][mask, sl] = wx * c + w * cx
            out[2][mask, sl] = wz * c + w * cz
        for actual, expected in zip(out, ref):
            err = abs(actual.sum(axis=1) - expected.sum(axis=1)).max()
            require(err < 1e-9, "changed additive envelope")
            self.error = max(self.error, err)
        return p, det, out
