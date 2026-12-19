"""Physical-space patch on two exact, individually regular ruled turn volumes."""

from itertools import product

import numpy as np

from chart import axes
from elastic import integrate
from turn import space


def real(q):
    return np.longdouble(q.numerator) / np.longdouble(q.denominator)


def polynomials(polys, dtype=np.longdouble):
    rows = [polys] + [[p.diff(t) for p in polys] for t in axes]
    powers = sorted({m for row in rows for p in row for m in p})
    ijk = np.array(powers).T
    coef = np.array(
        [[[real(p.get(m, 0)) for p in row] for row in rows] for m in powers],
        dtype=dtype,
    ).reshape(len(powers), -1)

    def evaluate(pts):
        mon = np.ones((len(pts), len(powers)), dtype)
        for a, b in zip(pts.T, ijk):
            mon *= np.polynomial.polynomial.polyvander(a, max(b))[:, b]
        return (mon @ coef).reshape(len(pts), 4, -1)

    return evaluate


class Field:
    def __init__(self, mesh, cell, index):
        side = cell[0]
        self.ids = np.array([i for i in index if mesh.basis[i][side]])
        self.mapping = polynomials(mesh.maps[side])
        self.values = polynomials([mesh.basis[k][side] for k in self.ids])
        self.mesh = mesh

    def evaluate(self, pts):
        q = self.mapping(pts)
        v = self.values(q[:, 0])
        X = self.mesh.origin + q[:, 0] @ self.mesh.frame
        return X, q[:, 1:] @ self.mesh.frame, v[:, 0], self.mesh.inverse @ v[:, 1:]


def boundary(mesh):
    for cell in mesh.frames:
        for axis, side in product(range(3), range(2)):
            if axis == 0 and side != cell[0]:
                continue
            p = np.zeros(3)
            p[axis] = side
            a, b = np.eye(3)[[(axis + 1) % 3, (axis + 2) % 3]]
            if not side:
                a, b = b, a
            for u, v in [(a, a + b), (a + b, b)]:
                yield cell, np.array([p, p + u, p + v])


class Cavity:
    extended = True

    def __init__(self, turn, alpha, mode):
        self.bound = turn.certificate(alpha)
        self.maps = turn.maps(alpha)
        self.frame = np.array([[real(v) for v in row] for row in turn.triad])
        self.origin = np.array([real(v) for v in turn.origin])
        self.inverse = (self.frame / np.sum(self.frame**2, axis=1)[:, None]).T
        self.basis = space(turn, alpha, mode)
        self.keys = range(len(self.basis))
        self.frames = {(i, "hex"): np.vstack((np.zeros(3), np.eye(3))) for i in (0, 1)}

    def solve(self, n, E, nu, body, traction, *, residual_limit):
        if not (0 < residual_limit < 1 and E > 0 and -1 < nu < 0.5 and n >= 5):
            raise ValueError("invalid material or rule")
        return integrate(
            self, n, E, nu, body, traction, residual_limit, Field, boundary
        )
