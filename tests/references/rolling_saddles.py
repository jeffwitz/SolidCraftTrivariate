"""Independent numerical cross-check on the analytic saddle supports.
Uses the three offset equations in contact coordinates. The production
proof uses a six-variable system, interval derivatives and no square roots
of normal lengths. Numerical point probes cannot replace that proof.
"""

import csv
import sys
from math import comb
from fractions import Fraction

import numpy as np


def unit(n):
    # Analytic extension for complex-step Jacobians, without conjugation.
    return n / np.sqrt((n * n).sum(axis=-1, keepdims=True))


def offsets(u, x):
    v, s, t = x.T
    z = np.zeros_like(v)
    # First support at w=0. Second support at v=0.
    a = np.stack([42 * u, 36 * v, 6 * u * v], axis=1)
    b = np.stack([42 * s, 4 * s * t, 30 * t], axis=1)
    na = unit(np.stack([-216 * v, -252 * u, 1512 + z], axis=1))
    nb = unit(np.stack([-120 * t, 1260 + z, -168 * s], axis=1))
    return a + 2 * na, b + 2 * nb, a, b


def residual(u, x):
    ca, cb, *_ = offsets(u, x)
    return ca - cb


def basis(n, t):
    return np.stack(
        [comb(n, i) * t**i * (1 - t) ** (n - i) for i in range(n + 1)], axis=1
    )


def check(path):
    with open(path) as stream:
        rows = list(csv.DictReader(stream))
    n = max(int(r["i"]) for r in rows)
    net = np.array(
        [[float(Fraction(r[k])) for k in ("Xw", "Yw", "Zw", "w")] for r in rows]
    ).reshape(n + 1, 4, 4)
    h = np.linspace(0, 1, 1025)
    u = 0.2 + 0.6 * h
    x = np.stack([np.full_like(u, 2 / 36), u, np.full_like(u, 2 / 30)], axis=1)
    for _ in range(8):
        columns = [
            residual(u, x + 1j * 1e-20 * step).imag / 1e-20 for step in np.eye(3)
        ]
        jac = np.stack(columns, axis=-1)
        x -= np.linalg.solve(jac, residual(u, x)[..., None])[..., 0]
    c, other, a, b = offsets(u, x)
    assert np.max(np.linalg.norm(c - other, axis=1)) < 1e-11
    # True rational conic through the two analytic contacts. Integrating a
    # radial error alone would miss a drift in the section plane.
    m = (a + b) / 2 - c
    w = np.linalg.norm(m, axis=1)[:, None] / 2
    conic = np.stack([a, w * c + m / w, b], axis=1)
    z = np.linspace(0, 1, 65)
    exact = np.einsum("zi,uik->uzk", basis(2, z), conic)
    exact /= 1 + 2 * (w[:, None, :] - 1) * z[None, :, None] * (1 - z[None, :, None])
    spline = np.einsum("ui,zj,ijk->uzk", basis(n, h), basis(3, z), net, optimize=True)
    diff = np.linalg.norm(spline[:, :, :3] / spline[:, :, 3:] - exact, axis=2)
    print("Probe count", diff.size)
    print("Maximum contact discrepancy in mm", diff[:, [0, -1]].max())
    print("Maximum surface discrepancy in mm", diff.max())
    assert diff.max() < float(sys.argv[2])


if __name__ == "__main__":
    check(sys.argv[1])
