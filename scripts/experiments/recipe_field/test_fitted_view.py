"""Exercise the postprocessor only, without invoking any solver."""

import unittest
from unittest.mock import patch
import numpy as np
import fitted_view as v


class Display(unittest.TestCase):
    def test_cells(self):
        rng = np.random.default_rng(81495)
        for k in range(52):
            n = 2 ** (k % 4)
            transform = np.roll(np.eye(3), k % 3, axis=1) * rng.uniform(0.5, 4)
            translation = rng.uniform(-12, 12, 3)
            pts, mid, ids = v.lattice(n)
            np.testing.assert_allclose(pts[ids].mean(1), mid)
            corners = (pts @ transform + translation)[ids]
            j = corners[:, [1, 3, 4]] - corners[:, 0:1]
            self.assertTrue(np.all(np.linalg.det(j) > 0))
            for i, side in np.ndindex(3, 2):
                x, c, faces = v.lattice(n, (i, side))
                np.testing.assert_allclose(x[faces].mean(1), c)
                self.assertTrue(np.all(c[:, i] == side))
                a, b, _, d = np.moveaxis((x @ transform + translation)[faces], 1, 0)
                self.assertTrue(
                    np.all(np.cross(b - a, d - a) @ transform[i] * (2 * side - 1) > 0)
                )

    def test_no_interface_averaging(self):
        g = np.zeros((3, 3, 3))
        g[0, 0, 1] = 1
        g[1, 0, 1] = -1
        p, c = v.values(np.zeros((3, 3)), np.zeros((3, 3)), g, 2, 8, 2)
        self.assertGreater(p["point_stress_mpa"][0, 0, 1], 0)
        self.assertLess(p["point_stress_mpa"][1, 0, 1], 0)
        self.assertEqual(c["von_mises_mpa"][0], 0)
        g[0, 0, 0] = np.nan
        with self.assertRaises(ValueError):
            v.values(np.zeros((3, 3)), np.zeros((3, 3)), g, 2, 8, 2)

    def test_wrong_map_or_field(self):
        with patch.object(v, "HEX_SHA", "wrong"), self.assertRaises(ValueError):
            v.checked_field()
        with patch.object(v, "FIELD", "wrong"), self.assertRaises(ValueError):
            v.checked_field()
