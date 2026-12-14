"""Homogeneous speed changes on positive rational tensor charts."""
import unittest
from fractions import Fraction

import numpy as np
from scripts.experiments.sweep_gauge import retime


class SweepGauge(unittest.TestCase):
    def test_projective_identity(self):
        rng = np.random.default_rng(907)
        for i in range(50):
            a = i % 3
            net = rng.integers(1, 100, size=(4, 4, 4, 4))
            speed = Fraction(int(rng.integers(1, 20)), int(rng.integers(1, 20)))
            parent = dict(shape=[4]*3, degrees=[3]*3, controls=net.reshape(-1, 4).tolist())
            moved = retime(parent, a, speed)
            def value(controls, t):
                row = np.moveaxis(np.asarray(controls, float).reshape(net.shape), a, 0)
                for _ in range(3):
                    row = (1-t)*row[:-1] + t*row[1:]
                return row[0, ..., :3]/row[0, ..., 3:]
            for t in (0., rng.random(), 1.):
                s = float(speed)*t/(1-t+float(speed)*t)
                np.testing.assert_allclose(value(parent["controls"], s),
                                           value(moved["controls"], t), rtol=1e-13)
        with self.assertRaises(ValueError):
            retime(parent, 0, Fraction(0))
        with self.assertRaises(ValueError):
            retime(dict(parent, shape=[5,4,4]), 0, Fraction(1))
