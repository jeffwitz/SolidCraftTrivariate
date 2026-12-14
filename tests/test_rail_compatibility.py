"""Known transverse derivative ratios on transformed tensor patches."""

import unittest
import numpy as np
from scripts.experiments.rail_compatibility import rank_check


class RankTest(unittest.TestCase):
    def test_exact_degree(self):
        rng = np.random.default_rng(413)
        for i in range(50):
            degree = i % 4
            offset = rng.integers(-100, 100, 3)
            scale = int(rng.integers(1, 100))
            net = np.empty((4, 2, 2, 4), dtype=object)
            # X=(3t, (1+t^degree)*u + v, u*v) along u=v=0.
            from math import comb

            for j in range(4):
                y = 3 + 3 * comb(j, degree) // comb(3, degree)
                for a in range(2):
                    for b in range(2):
                        pos = offset + scale * np.roll([j, a * y + 3 * b, a * b], i % 3)
                        net[j, a, b] = [*map(int, pos), 1]
            k = i % 3
            net = net.transpose(k, (k + 1) % 3, (k + 2) % 3, 3)
            rail = [[(1 - k) % 3, False], [(2 - k) % 3, False]]
            r = rank_check(net, rail)
            self.assertEqual(r["free_derivative_modes"], 3 - degree)
        with self.assertRaises(ValueError):
            rank_check(np.zeros((4, 2, 2, 4), dtype=object), [[1, False], [2, False]])
