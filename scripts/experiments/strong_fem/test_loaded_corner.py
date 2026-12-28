"""Independent checks for non-dyadic sizing, site placement and the spectrum."""

from fractions import Fraction as F
import unittest
import numpy as np
from cvxopt import cholmod, spmatrix
from scipy import sparse
from loaded_corner import active_sites, local_counts
from stiffness_spectrum import spectrum
from leaf_geometry import UNIT, check_cover


class Checks(unittest.TestCase):
    def setUp(self):
        self.tile = dict(
            id="q", d=[1, 1, 1], net=[[0, 0, 1], [0, 2, 1], [3, 0, 1], [3, 2, 1]]
        )
        self.start = [(0, UNIT, UNIT)]

    def test_sizing(self):
        leaves = local_counts([self.tile], self.start, {(0, 0): 3}, 1)
        check_cover(leaves, 1)
        self.assertEqual(len(leaves), 6)
        self.assertEqual(leaves[0], (0, (0, F(1, 3)), (0, F(1, 2))))
        self.assertEqual(local_counts([self.tile], self.start, {}, 1), self.start)
        with self.assertRaises(ValueError):
            local_counts([self.tile], self.start, {(0, 0): 3}, 1, 5)

    def test_sites(self):
        with self.assertRaises(ValueError):
            active_sites([self.tile], [], 10)
        pts = active_sites([self.tile], [(0, (F(1, 3), F(2, 3)), UNIT)], 10)
        np.testing.assert_allclose(pts, [[1.413, 1.174, 1.73], [1.413, 1.174, 8.27]])

    def test_spectrum(self):
        rng = np.random.default_rng(42)
        x = rng.normal(size=(25, 25))
        a = x.T @ x + np.eye(len(x))
        d = np.diag(1 / np.sqrt(np.diag(a)))
        for scale in [np.ones(len(x)), np.geomspace(0.01, 100, len(x))]:
            lower = sparse.tril(scale[:, None] * a * scale, format="coo")
            c = spmatrix(
                lower.data,
                lower.row.astype(np.int64),
                lower.col.astype(np.int64),
                size=lower.shape,
            )
            factor = cholmod.symbolic(c)
            cholmod.numeric(c, factor)
            s = spectrum(lower, factor)
            np.testing.assert_allclose(s["kappa"], np.linalg.cond(d @ a @ d), rtol=1e-8)
        with self.assertRaises(ValueError):
            spectrum(-lower, None)
