"""Independent checks of the assembled forms. Run after core.py in work dir."""

import unittest
import json
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from bands import Band, section_forms, combine
from read_field import band_values
from material_intervals import inputs, axes


class TestPair(unittest.TestCase):
    def setUp(self):
        self.d, j = inputs()
        self.s = list(axes(self.d))
        self.mat = j["material"]
        self.x = np.stack(
            np.meshgrid(*[(a.t[1:-2] + a.t[2:-1]) / 2 for a in self.s], indexing="ij"),
            axis=-1,
        )

    def test_patch(self):
        E = self.mat["young_mpa"]
        nu = self.mat["poisson"]
        g = np.diag([-nu, -nu, 1])
        spin = np.array([[0, 1, -1], [-1, 0, 1], [1, -1, 0]])
        for q in (6, 9):
            K = sp.load_npz(f"K{q}.npz")
            f = np.load(f"f{q}.npy")
            v = json.loads(Path(f"sizes{q}.json").read_text())
            u = (self.x @ g).ravel()
            self.assertAlmostEqual(u @ (K @ u) / (E * v["volume"]), 1, places=10)
            self.assertLess(
                np.linalg.norm(K @ (self.x @ spin).ravel()) / np.linalg.norm(K @ u),
                1e-10,
            )
            self.assertAlmostEqual(f @ u[2::3] / v["area"], self.d.box[2, 1], places=10)

    def test_wall_work(self):
        # For affine hydrostatic stress I, divergence theorem reduces the
        # coupling to wall flux: every other face has zero trace. Integrate
        # on the original sketches, not on the fitted interior chart.
        from turn_sector import Turn
        from bands import ClearTurn

        for clear in (False, True):
            b = Band(self.d, clear)
            turn = ClearTurn(self.d) if clear else Turn(self.d)
            plane, _ = section_forms(b, self.s, 4)
            B = combine(b, self.s, plane, self.mat, True)
            v = self.x * (1 - 2 * self.mat["poisson"]) / self.mat["young_mpa"]
            actual = (v.ravel() @ B).reshape(*b.shape, 3)
            expect = np.zeros_like(actual)
            for i, (arc, a, c) in enumerate(turn.sides):
                for j in range(16):
                    xi, w = np.polynomial.legendre.leggauss(4)
                    q = (j + (xi + 1) / 2) / 16
                    tang = arc(a + (c - a) * q, 1) * (c - a) * (-1 if clear else 1)
                    nds = np.c_[tang[:, 1], np.zeros(len(q)), -tang[:, 0]]
                    flux = b.u((2 - i - q) / 2)[:, b.active].T @ (nds * w[:, None] / 32)
                    expect[:, 0] += (
                        flux[:, None, :]
                        * b.y.integrate(0, 1)[None, 2:-2, None]
                        * (b.y1 - b.y0)
                    )
            np.testing.assert_allclose(actual, expect, atol=2e-10)

    def test_local_strain(self):
        rng = np.random.default_rng(77)
        for clear in (False, True):
            b = Band(self.d, clear)
            t = rng.uniform([0, 0, b.y0], [1, b.end, b.y1], (100, 3))
            v = rng.normal(size=(len(b.active) * b.nr, b.shape[-1], 3))
            x, u, G = band_values(b, v, t)
            h = rng.normal(size=t.shape) * 1e-7
            a, p, _ = band_values(b, v, t + h)
            c, m, _ = band_values(b, v, t - h)
            np.testing.assert_allclose(
                p - m, np.einsum("ijk,ik->ij", G, a - c), atol=1e-11
            )


if __name__ == "__main__":
    unittest.main()
