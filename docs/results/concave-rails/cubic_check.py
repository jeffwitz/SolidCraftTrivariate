"""Diagnostic against Q2 restriction and independent Cox-de Boor evaluation."""

from scipy.interpolate import BSpline
import numpy as np
from cubic import assemble_grid, axis, clustered
from mesh import bern
from recipe import build, cuts


def extraction(grid, mult):
    knots = [float(x) for x, _ in grid[1:]]
    t = np.r_[np.zeros(4), np.repeat(knots, mult), np.ones(4)]
    size = len(t) - 4
    bs = BSpline(t, np.eye(size), 3)
    for (a, b), sl, E in axis(grid, mult)[1]:
        a, b = float(a), float(b)
        s = np.array([0.03, 0.22, 0.71, 0.96])
        exact = bs(a + (b - a) * s)
        approx = np.zeros_like(exact)
        approx[:, sl] = bern(s, 3) @ E
        assert np.max(abs(exact - approx)) < 1e-12


def check(case, m, mult):
    for grid in (cuts(2), cuts(m // 2), clustered(m), clustered(m // 2, 0)):
        extraction(grid, mult)
    coarse, _, _ = build(case, m // 2, 0, 2, True, m, True, clustered)
    refined, X, _, _, _ = assemble_grid(case, m, mult)
    t = np.array([0.0, 0.25, 0.6, 1.0])

    def op(n):
        B = bern(t, n)
        return np.kron(B, np.kron(B, B))

    A, B = op(2), op(3)
    err = 0
    for (h, _, _, c, p, addr), (H, ids, R, k, r, key) in zip(
        coarse, refined, strict=True
    ):
        assert (c, p, addr) == (k, r, key)
        assert np.min(H[:, 3]) > 0
        assert abs(R.sum(1) - 1).max() < 1e-12
        assert abs(R @ X[ids] - H[:, :3] / H[:, 3:]).max() < 1e-10
        err = max(err, abs(A @ h - B @ H).max() / abs(h).max())
    print(case, m, mult, len(coarse), err, flush=True)
    assert err < 1e-12


if __name__ == "__main__":
    for case in ("step", "pocket", "boss"):
        for m in (8, 12, 16):
            check(case, m, 1)
    check("step", 8, 3)
