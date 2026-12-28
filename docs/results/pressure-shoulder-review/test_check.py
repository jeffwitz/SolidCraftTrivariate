"""Regression checks for the CSV-only replication and extrapolation."""

import math
import unittest

from check import compare, delta, fit


class CrossCheck(unittest.TestCase):
    def test_signed_work_and_global_vector_norm(self):
        # The second station is unloaded but contributes a nonzero difference.
        w = {"a": 7, "b": 8}
        v = {"a": [3, 4, 0, 0, 0, 2], "b": [3, 4, 0, 0, 0, 0]}
        self.assertEqual(compare(w, v, "a", "b"), (-12.5, 40.0))
        e, u = compare(w, v, "b", "a")
        self.assertAlmostEqual(e, 100 / 7)
        self.assertAlmostEqual(u, 200 / math.sqrt(29))

    def test_unequal_ratios(self):
        counts = [11, 40, 191]
        for order in [0.2, 0.9, 1.0, 2.5]:
            a, b, c = [2 - 3 * n ** (-order) for n in counts]
            power, factor = fit(counts, (b - a) / (c - b))
            self.assertAlmostEqual(power, order, places=9)
            self.assertAlmostEqual(c + factor * (c - b), 2, places=12)

    def test_invalid_fits(self):
        self.assertIsNone(fit([2, 4, 8], 0.5))
        with self.assertRaises(ValueError):
            fit([2, 2, 8], 2)
        with self.assertRaises(ValueError):
            delta([1, 2], [1])


if __name__ == "__main__":
    unittest.main()
