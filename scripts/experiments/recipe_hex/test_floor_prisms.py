"""Independent straight-prism oracles, curved-edge checks and atomic refusals."""

import unittest
import numpy as np
from src.exact.bernstein import Q, elevate
from floor_partition import Panel, boundary, compare_boundary, area, bridge
from floor_quality import measure
from floor_matrix import basis


class FloorPrisms(unittest.TestCase):
    def test_seeded_affine(self):
        g = np.random.default_rng(1328)
        for _ in range(50):
            a, b, c = map(int, g.integers(2, 17, 3))
            phi = np.array([[0, 0], [a, 0], [0, b]], object) * Q(1)
            reference = np.array(
                [[a, -a / np.sqrt(3), 0], [0, 2 * b / np.sqrt(3), 0], [0, 0, c]]
            )
            oracle = np.linalg.cond(reference)
            for scale, rotate, offset in [
                (Q(1), np.eye(2, dtype=int), 0),
                (Q(3, 8), np.array([[0, 1], [-1, 0]]), g.integers(-15, 16, 2).tolist()),
            ]:
                x = scale * (phi @ rotate) + offset
                item = Panel(x[:2], x[2], True)
                report = measure([item], np.array([scale * c]))
                self.assertAlmostEqual(report["sample"], oracle, 11)
                self.assertLess(report["lower_strict"], oracle)
                self.assertGreaterEqual(report["upper"] + 1e-12, oracle)
                self.assertEqual(area(boundary([item])), scale**2 * a * b / 2)

    def test_curved(self):
        # h = -x(1-x) along the sole curved edge, unit triangle otherwise.
        edge = elevate(
            np.array([[0, 0], [Q(1, 2), -Q(1, 2)], [1, 0]], object) * Q(1), 3
        )
        item = Panel(edge, np.array([Q(0), Q(1)]), True)
        self.assertEqual(area(boundary([item])), Q(2, 3))
        x, w, b = basis(True, 6)
        y, j = item.chart(x)
        self.assertAlmostEqual(w @ np.linalg.det(j), 2 / 3, 12)
        self.assertLess(abs(b.sum(1)).max(), 1.0e-12)
        for i, d in enumerate(1.0e-6 * np.eye(2)):
            diff = (item.chart(x + d)[0] - item.chart(x - d)[0]) / 2.0e-6
            np.testing.assert_allclose(diff, j[:, :, i], atol=5.0e-10, rtol=0)
        t = np.linspace(0, 1, 7)
        xy = item.chart(np.column_stack([t, t * 0]))[0]
        np.testing.assert_allclose(xy[:, 1], t * (t - 1), atol=1.0e-14)

    def test_refusals(self):
        p = np.array([[0, 0], [1, 0], [0, 1]], object) * Q(1)
        item = Panel(p[:2], p[2], True)
        old = p.copy()
        for apex in [p[1], np.array([0, Q(1, 1000)], object)]:
            with self.assertRaises(ValueError):
                measure([Panel(p[:2], apex, True)], np.array([Q(1)]))
        with self.assertRaises(ValueError):
            compare_boundary(boundary([item]), [Panel(p[:2], 2 * p[2], True)])
        with self.assertRaises(ValueError):
            bridge([p[:2]], [], [])
        np.testing.assert_array_equal(p, old)
