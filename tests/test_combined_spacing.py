"""Balance a movable seam without degrading sampled map conditioning."""
import sys
import unittest
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/experiments"))
from combined_spacing import choose, metrics


class CombinedSpacing(unittest.TestCase):
    def test_seeded_boxes(self):
        rng = np.random.default_rng(413)
        for i in range(50):
            axis = i % 3
            sides = {j: bool(i & (1 << j)) for j in range(3) if j != axis}
            net = np.array(list(product(range(3), repeat=3)))
            net[:, axis] = np.array([0, 3, 5])[net[:, axis]]
            net = np.roll(net, i//3, axis=1)*int(rng.integers(1, 100))
            net += rng.integers(-100, 100, 3)
            parent = dict(shape=[3]*3, degrees=[1]*3,
                          knots=[[[0, 1]]*2+[[1, 2]]+[[1, 1]]*2]*3,
                          controls=[[*map(int, p), 1] for p in net])
            seam = Fraction(1, 2)
            score, cond = metrics(parent, axis, seam)
            best, after, step, moved = choose(parent, axis, seam, sides)
            self.assertAlmostEqual(score, .4)
            self.assertGreaterEqual(best, score)
            self.assertLessEqual(after, cond)
            self.assertEqual(step == 0, moved is parent)
        parent["controls"][0][-1] = -1
        with self.assertRaises(ValueError):
            choose(parent, axis, seam, sides)
