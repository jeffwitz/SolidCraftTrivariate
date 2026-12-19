"""Independent checks of the displacement controls and raw tensor scores."""

import unittest
import json
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from rings import Ring
from ring_oracle import lame
from control import inverse
from material_intervals import REF


class TestControls(unittest.TestCase):
    def test_schur(self):
        # Two independent vertical springs of unequal stiffness: uniform
        # displacements and a single mean constraint give different forces.
        K = sp.diags([1.0, 3.0], format="csr")
        m = np.ones(2, bool)
        w = np.full(2, 0.5)
        z = inverse(K, m, w)
        d = -2.0
        R = d / (w @ z)
        np.testing.assert_allclose(z * R, [-3.0, -1.0])
        self.assertAlmostEqual(R, -6.0)
        self.assertAlmostEqual((K @ np.full(2, d)).sum(), -8.0)

    def test_annulus(self):
        h = Ring(15.0, 1.0, False)
        a, b = h.a, h.b
        self.assertAlmostEqual(
            lame(h)(a)[0],
            (1 + h.nu) * a * (b * b + (1 - 2 * h.nu) * a * a) / (h.E * (b * b - a * a)),
        )
        f = Ring(15.0, 10.0, True)
        u = lame(f)
        self.assertAlmostEqual(u(f.a)[0], f.travel)
        np.testing.assert_allclose(
            u(np.nextafter(f.c, f.a))[:2], u(f.c)[:2], atol=1e-12
        )
        self.assertAlmostEqual(u(f.b)[1], 0)

    def test_expansion(self):
        # Affine Cartesian expansion has zero shear and equal normal strains.
        h = Ring(15.0, 10.0, True)
        v = h.s.t[1:-2] / 2 + h.s.t[2:-1] / 2
        coeff = np.zeros(h.m)
        coeff[: h.n] = np.concatenate(
            [
                grid.ravel()[idx]
                for grid, idx in zip(np.meshgrid(v, v, indexing="ij"), h.pick)
            ]
        )
        r = np.linspace(h.a, h.b, 83)
        theta = np.linspace(0.13, 1.52, len(r))
        u, w, e, t, s = [p @ coeff for p in h.shape(r, theta)]
        np.testing.assert_allclose(
            [u, w, e, t, s], [r, r * 0, r * 0 + 1, r * 0 + 1, r * 0], atol=1e-13
        )

    def test_archive(self):
        def vm(z):
            v = np.linalg.eigvalsh(z)
            return np.linalg.norm(v - np.roll(v, 1, axis=-1), axis=-1) / np.sqrt(2)

        raw = np.load("stresses.npz")
        old = np.load(REF / "stresses.npz")
        x = old["xyz"]
        metrics = json.loads(Path("metrics.json").read_text())
        count = 0
        for tag, z in metrics.items():
            if "energy_error" not in z:
                continue
            self.assertLess(z["work_error"], 1e-9)
            truth = vm(old["P5"] if tag[0] == "M" else raw["Uref"])
            field = vm(raw[tag])
            for (i, j), row in zip(np.ndindex(2, 2), z["profiles"]):
                a = field[i, j]
                b = truth[i, j]
                p = x[i, j]
                err = np.sqrt(np.sum((a - b) ** 2) / np.sum(b**2))
                peak = abs(a.max() / b.max() - 1)
                motion = np.linalg.norm(p[a.argmax()] - p[b.argmax()])
                same = (p[a.argmax(), 0] < 10) == (p[b.argmax(), 0] < 10)
                np.testing.assert_allclose(
                    [err, peak, motion],
                    [row[k] for k in ("vm", "error", "motion")],
                    rtol=0,
                    atol=1e-11,
                )
                self.assertEqual(
                    row["passed"],
                    bool(
                        err <= 0.05
                        and peak <= 0.05
                        and (j or (same and motion <= 0.75))
                    ),
                )
                count += 1
        self.assertEqual(count, 32)


if __name__ == "__main__":
    unittest.main()
