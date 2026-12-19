"""Independent physical checks on the two assembled phases and archived fields."""

import json
import unittest
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from material_intervals import axes, REF
from skin import design, CORE, SKIN, NU, TRAVEL
from sleeves import Sleeve
from read_field import band_values


class Checks(unittest.TestCase):
    def test_patch(self):
        d, _, _ = design()
        s = list(axes(d))
        x = np.stack(
            np.meshgrid(*[(a.t[1:-2] + a.t[2:-1]) / 2 for a in s], indexing="ij"),
            axis=-1,
        )
        z = (x @ np.diag([-NU, -NU, 1])).ravel()
        for q in (6, 9):
            v = json.loads(Path(f"sizes{q}.json").read_text())
            K = sp.load_npz(f"bulk{q}.npz")
            self.assertAlmostEqual(
                z @ (K @ z) / (SKIN * v["skin"] + CORE * v["core"]), 1.0, places=10
            )

    def test_physical_bond(self):
        d, _, _ = design()
        rng = np.random.default_rng(20261219)
        for clear in (False, True):
            b = Sleeve(d, clear)
            coef = rng.normal(size=(b.shape[0] * b.shape[1], b.shape[-1], 3))
            x = np.r_[rng.uniform(0.01, 0.49, 60), rng.uniform(0.51, 0.99, 60)]
            t = np.c_[x, np.full_like(x, 0.5), rng.uniform(b.y0, b.y1, len(x))]
            # Exact same location and value across the bond; tangential
            # derivatives agree but the normal derivative may differ.
            p, u, g = band_values(b, coef, t)
            t[:, 1] = np.nextafter(0.5, 0.0)
            q, v, h = band_values(b, coef, t)
            np.testing.assert_allclose(p, q, atol=1e-12)
            np.testing.assert_allclose(u, v, atol=1e-12)
            J = b.plane(*t[:, :2].T, geom=True)[1]
            tangent = np.c_[J[:, 0, 0], x * 0, J[:, 0, 1]]
            np.testing.assert_allclose(
                np.einsum("pij,pj->pi", g - h, tangent), 0.0, atol=1e-10
            )
            np.testing.assert_allclose((g - h)[:, :, 1], 0.0, atol=1e-11)
            self.assertGreater(np.max(abs(g - h)), 1.0)
            for r in (0.25, 0.75):
                t[:, 1] = r
                delta = rng.normal(size=t.shape) * 1e-7
                a, f, _ = band_values(b, coef, t + delta)
                c, j, _ = band_values(b, coef, t - delta)
                G = band_values(b, coef, t)[2]
                np.testing.assert_allclose(
                    f - j, np.einsum("pij,pj->pi", G, a - c), atol=1e-11
                )

    def test_control(self):
        from target import D

        self.assertEqual(D, TRAVEL)
        data = json.loads(Path("metrics.json").read_text())
        for key in ["bulk6", "band6", "bulk9", "band9", "coarse", "fine"]:
            r = data[key]
            self.assertTrue(r["algebra"])
            self.assertAlmostEqual(2 * r["energy"] / r["reaction"], D, places=11)
        for q in ("6", "9"):
            for row in data["bulk" + q]["bonds"]:
                self.assertAlmostEqual(
                    row["relative"], 2 * (SKIN - CORE) / (SKIN + CORE), places=11
                )

    def test_raw(self):
        def vm(z):
            p = np.linalg.eigvalsh(z)
            return np.sqrt(((p - np.roll(p, 1, axis=-1)) ** 2).sum(-1) / 2)

        archive = np.load("stresses.npz")
        x = np.load(REF / "stresses.npz")["xyz"]
        m = json.loads(Path("metrics.json").read_text())
        ref = vm(archive["fine"])
        n = 0
        for key in ["bulk6", "band6", "bulk9", "band9", "coarse"]:
            values = vm(archive[key])
            self.assertEqual(values.shape, (2, 2, 2224))
            for (i, j), row in zip(np.ndindex(2, 2), m[key]["profiles"]):
                z = values[i, j]
                w = ref[i, j]
                a = x[i, j, z.argmax()]
                b = x[i, j, w.argmax()]
                err = np.sqrt(np.sum((z - w) ** 2) / np.sum(w * w))
                peak = abs(z.max() / w.max() - 1)
                motion = np.linalg.norm(a - b)
                np.testing.assert_allclose(
                    [row[k] for k in ("vm", "error", "motion")],
                    [err, peak, motion],
                    atol=1e-10,
                    rtol=0,
                )
                self.assertEqual(
                    row["passed"],
                    bool(
                        err <= 0.05
                        and peak <= 0.05
                        and (j or (motion <= 0.75 and (a[0] < 10) == (b[0] < 10)))
                    ),
                )
                n += 1
        self.assertEqual(n, 20)


if __name__ == "__main__":
    unittest.main()
