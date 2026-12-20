"""Field compatibility, load and refusal regressions for certified columns."""

from copy import deepcopy
import os
import sys
import unittest
import numpy as np
import test_recipe_sweep as geo

sys.path.insert(0, str(geo.ROOT / "scripts"))
from native_analysis.recipe_space import Space, response, OutsideRecipe  # noqa:E402
from native_analysis.recipe_elastic import solve  # noqa:E402

MAT = {"young_mpa": 2.0, "poisson": 0.0}


def site(s, i, field, z):
    row = s.rows[i]
    return response(
        s.charts[row["column"]],
        s.h * row["layer"],
        s.h,
        s.coefficients(field, i),
        np.array([[0.173, 0.831, z], [0.83, 0.24, z]]),
        MAT,
    )


@unittest.skipUnless(geo.EXE.exists(), "build physical-grid-cells")
class SpaceTests(unittest.TestCase):
    def test_seeded(self):
        rng = np.random.default_rng(591018)
        for k, (p, v) in enumerate(geo.generated()):
            if k >= 3 and os.getenv("SCT_SWEEP_FULL") != "1":
                break
            s = Space(geo.decode(p))
            self.assertEqual(len(np.unique(s.ids)), s.size)
            self.assertTrue(all(len(set(row.flat)) == row.size for row in s.ids))
            # Arbitrary global coefficients, not coefficients of the computed solution.
            u = rng.normal(size=(s.size, 3))
            for i, r in enumerate(s.rows):
                j = r["layer"]
                if j == 0 or r["column"] != 0:
                    continue
                a, b = site(s, i - 1, u, 1.0), site(s, i, u, 0.0)
                for x, y in zip(a[:2], b[:2]):
                    np.testing.assert_allclose(x, y, atol=2.0e-12)
                if j == r["floor"]:
                    self.assertGreater(np.linalg.norm(a[2] - b[2]), 1.0e-6)
                else:
                    np.testing.assert_allclose(a[2:], b[2:], atol=2.0e-12)

    def test_disconnected(self):
        r = geo.decode(geo.uncut(3, 3, 0, 0, 4))
        clipped = deepcopy(r)
        clipped[1]["controls"][0][0] = "100"
        with self.assertRaisesRegex(ValueError, "axial"):
            Space(clipped)
        with self.assertRaisesRegex(ValueError, "unpaired"):
            Space(r[4:])
        with self.assertRaises(OutsideRecipe):
            Space(r * 30)

    def test_affine_compression(self):
        p = geo.uncut(3, 4, 0, 0, 4)
        for recipe, k in [(p, 1), (geo.moved(p), 2)]:
            s = Space(geo.decode(recipe))
            u, score = solve(s, MAT, 8, lambda x: np.array([0.0, 0.0, -1.0]))
            self.assertLess(score["relative_residual"], 1.0e-10)
            np.testing.assert_allclose(
                score["reaction_force_n"], [0, 0, k * k * 12 * np.pi], atol=1.0e-9
            )
            for i in range(len(s.rows)):
                x, y, e, stress = site(s, i, u, 0.53)
                np.testing.assert_allclose(y, -0.5 * x * [0, 0, 1], atol=1.0e-10)
                np.testing.assert_allclose(
                    stress, [np.diag([0, 0, -1])] * 2, atol=1.0e-10
                )
