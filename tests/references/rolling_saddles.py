"""Independent numerical cross-check on analytic saddle and dome supports.
Uses the three offset equations in contact coordinates. The production
proof uses a six-variable system, interval derivatives and no square roots
of normal lengths. Numerical point probes cannot replace that proof.
"""

import csv
import json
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


def dome_offsets(u, x):
    v, s, t = x.T
    z = np.zeros_like(v)
    def bump(x):
        return 2 * x * (1 - x)

    def edge(p):
        return np.stack([40 + z, 2 * (1 - 2 * p), 4 * (1 - 2 * p)], axis=1)

    a = np.stack([40 * u, 36 * v + bump(u), 2 * bump(u) + bump(v)], axis=1)
    b = np.stack([40 * s, bump(s) + bump(t), 32 * t + 2 * bump(s)], axis=1)
    da = np.stack([z, 36 + z, 2 * (1 - 2 * v)], axis=1)
    db = np.stack([z, 2 * (1 - 2 * t), 32 + z], axis=1)
    return a + 2 * unit(np.cross(edge(u), da)), b + 2 * unit(np.cross(db, edge(s))), a, b


def residual(u, x, offsets):
    ca, cb, *_ = offsets(u, x)
    return ca - cb


def basis(n, t):
    return np.stack(
        [comb(n, i) * t**i * (1 - t) ** (n - i) for i in range(n + 1)], axis=1
    )


def surface_table(path, h, z):
    with open(path) as stream:
        rows = list(csv.DictReader(stream))
    n = max(int(r["i"]) for r in rows)
    net = np.array(
        [[float(Fraction(r[k])) for k in ("Xw", "Yw", "Zw", "w")] for r in rows]
    ).reshape(n + 1, 4, 4)
    return np.einsum("ui,zj,ijk->uzk", basis(n, h), basis(3, z), net, optimize=True)


def native_halves(path, h, z, exact):
    """Read the actual external volume faces in the saved saddle body."""
    from scipy.interpolate import BSpline

    with open(path) as stream:
        body = json.load(stream)
    half = z[: len(z) // 2 + 1] * 2
    pieces = {}
    for face in body["boundary_regions"]:
        if face["lineage"].get("role") != "rolling_surface":
            continue
        r = face["region"]
        assert r["axis"] == 2 and not r["upper"]
        parent, = [v for v in body["parents"] if v["id"] == r["parent"]]
        net = np.array(parent["controls"], float).reshape(*parent["shape"], 4)
        knots = [a / b for a, b in parent["knots"][0]]
        line = BSpline(knots, net[:, :, 0], parent["degrees"][0])(h)
        knots = [a / b for a, b in parent["knots"][1]]
        values = BSpline(knots, line, parent["degrees"][1], axis=1)(half)
        # Determine which endpoint lies on which support by geometry alone.
        ends = values[0, [0, -1]]
        xyz = ends[:, :3] / ends[:, 3:]
        gaps = np.linalg.norm(xyz[:, None] - exact[0, [0, -1]], axis=2)
        end, wall = np.unravel_index(gaps.argmin(), gaps.shape)
        assert wall not in pieces
        pieces[wall] = values if end == wall else values[:, ::-1]
    a, b = pieces[0], pieces[1]
    np.testing.assert_allclose(a[:, -1, :3] / a[:, -1, 3:],
                               b[:, 0, :3] / b[:, 0, 3:], rtol=0, atol=1e-12)
    return np.concatenate([a, b[:, 1:]], axis=1)


def check(path, domes=False):
    h = np.linspace(0, 1, 1025)
    u = 0.45 + 0.1 * h if domes else 0.2 + 0.6 * h
    support = dome_offsets if domes else offsets
    x = np.stack([np.full_like(u, 2 / 36), u, np.full_like(u, 2 / 30)], axis=1)
    for _ in range(8):
        columns = [
            residual(u, x + 1j * 1e-20 * step, support).imag / 1e-20 for step in np.eye(3)
        ]
        jac = np.stack(columns, axis=-1)
        x -= np.linalg.solve(jac, residual(u, x, support)[..., None])[..., 0]
    c, other, a, b = support(u, x)
    assert np.max(np.linalg.norm(c - other, axis=1)) < 1e-11
    # True rational conic through the two analytic contacts. Integrating a
    # radial error alone would miss a drift in the section plane.
    m = (a + b) / 2 - c
    w = np.linalg.norm(m, axis=1)[:, None] / 2
    conic = np.stack([a, w * c + m / w, b], axis=1)
    z = np.linspace(0, 1, 65)
    exact = np.einsum("zi,uik->uzk", basis(2, z), conic)
    exact /= 1 + 2 * (w[:, None, :] - 1) * z[None, :, None] * (1 - z[None, :, None])
    if path.endswith(".json"):
        spline = native_halves(path, h, z, exact)
    else:
        spline = surface_table(path, h, z)
    diff = np.linalg.norm(spline[:, :, :3] / spline[:, :, 3:] - exact, axis=2)
    print("Probe count", diff.size)
    print("Maximum contact discrepancy in mm", diff[:, [0, -1]].max())
    print("Maximum surface discrepancy in mm", diff.max())
    assert diff.max() < float(sys.argv[2])


if __name__ == "__main__":
    check(sys.argv[1], "--domes" in sys.argv[3:])
