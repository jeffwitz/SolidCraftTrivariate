"""Interior seam motion on two adjacent tensor boxes."""
import unittest
from fractions import Fraction
from itertools import product

import numpy as np
from scripts.experiments.interface_gauge import join, move


class Seam(unittest.TestCase):
    def test_motion(self):
        rng = np.random.default_rng(591)
        unit = [[0, 1], [1, 1]]
        for k in range(50):
            axis = k % 3
            scale = int(rng.integers(1, 100))
            origin = rng.integers(-200, 200, 3)
            def parent(offset):
                coords = np.array(list(product(range(3), repeat=3)))
                coords[:, axis] += 2*offset
                xyz = np.roll(coords, k//3, axis=1)*scale + origin
                return dict(id=str(offset), degrees=[2]*3, shape=[3]*3,
                            knots=[[[0, 1]]*3+[[1, 1]]*3]*3,
                            controls=[[*map(int, row), 1] for row in xyz])
            def face(i):
                return dict(parent=str(i), upper=i == 0, axis=axis, domain=[unit]*2)
            link = dict(first=face(0), second=face(1),
                        orientation=dict(swap=False, flip_first=False, flip_second=False))
            body = dict(parents=[parent(0), parent(1)], interfaces=[link])
            cells = [dict(native_parent_id=str(i), domain=[[0, 1]]*3) for i in range(2)]
            chart, split = join(body, cells, "0", "1", axis)
            self.assertEqual(split[1]["domain"][axis], [.5, 1])
            half = Fraction(1, 2)
            moved = move(chart, axis, half, half)
            delta = np.array(moved["controls"])-2*np.array(chart["controls"])
            expected = np.zeros_like(delta)
            expected[len(delta)//2, (axis+k//3) % 3] = scale
            np.testing.assert_array_equal(delta, expected)
        with self.assertRaises(ValueError):
            move(chart, axis, half, Fraction(1))
        with self.assertRaises(ValueError):
            move(chart, axis, Fraction(1, 3), half)
        link["orientation"]["swap"] = True
        with self.assertRaises(ValueError):
            join(body, cells, "0", "1", axis)
