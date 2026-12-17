"""Empty grid layers, genuine slivers, and curved rails with equal endpoints."""

from fractions import Fraction as Q
import unittest

import numpy as np

from mixed_sections import level


def slot(axis, cells, k, shift, scale, thin=0):
    # Two boxes with the same abscissa, separated by a one-cell void.
    # A positive thin value extends the lower box by that fraction of one cell.
    pieces = []
    for a, b in [(0, k + thin), (k + 1, cells)]:
        row = np.array(
            [[Q(i, 3) for i in range(4)], *[[Q(i)] * 4 for i in [0, 1, 0, 1]]], object
        )
        row[2 * axis - 1] = a * Q(1, cells)
        row[2 * axis] = b * Q(1, cells)
        pieces.append(row * scale + shift)
    return dict(sections=pieces, caps=[])


def measure(m, axis, cells, shortcut=False):
    n = np.array([3, 1, 1])
    n[axis] = cells
    rows = np.indices(n).reshape(3, -1).T
    v, f, *_ = level(m, n, rows, shortcut)
    return rows, v, f


class ConstantRail(unittest.TestCase):
    def test_exact_slot(self):
        rng = np.random.default_rng(180421)
        for i in range(60):
            cells = int(rng.integers(3, 24))
            k = int(rng.integers(1, cells - 1))
            axis = 1 + i % 2
            scale = Q(int(rng.integers(1, 60)), int(rng.integers(1, 15)))
            shift = Q(int(rng.integers(-80, 81)), 7)
            with self.subTest(axis=axis, cells=cells, k=k):
                m = slot(axis, cells, k, shift, scale)
                rows, v, f = measure(m, axis, cells, bool(i % 3))
                occupied = rows[:, axis] != k
                np.testing.assert_array_equal(v[~occupied], 0)
                np.testing.assert_array_equal(f[~occupied], 0)
                powers = np.indices((5, 5, 5)) + 1
                moment = float(scale**3 / (3 * cells)) / powers.prod(0).ravel()
                np.testing.assert_allclose(
                    v[occupied],
                    np.broadcast_to(moment, v[occupied].shape),
                    rtol=1.0e-12,
                )
                area = scale**2 * (1 - Q(1, cells) if axis == 1 else 1)
                self.assertAlmostEqual(f.sum() / float(area), 1.0)

    def test_resolved_sliver_survives(self):
        for axis in (1, 2):
            width = Q(1, 2**32)
            m = slot(axis, 8, 4, 0, 1, width)
            rows, v, f = measure(m, axis, 8)
            strip = rows[:, axis] == 4
            self.assertTrue((v[strip, 0] > 0).all())
            self.assertAlmostEqual(v[strip, 0].sum() / float(width / 8), 1.0, places=4)
            if axis == 1:
                self.assertGreater(f[strip].sum(), 0.0)

    def test_equal_ends_can_bow(self):
        for axis in (1, 2):
            m = slot(axis, 8, 4, 0, 1)
            m["sections"][0][2 * axis, 1:3] += Q(1, 16)
            rows, v, _ = measure(m, axis, 8)
            # The cubic bump has integral (0+1/16+1/16+0)/4.
            self.assertAlmostEqual(v[rows[:, axis] == 4, 0].sum(), 1 / 32)
