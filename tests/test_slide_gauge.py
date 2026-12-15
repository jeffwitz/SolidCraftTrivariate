"""Sliding perimeter controls and transported field breaks."""
import unittest
from fractions import Fraction
from itertools import product

import numpy as np

from scripts.experiments.slide_trace import slide, supports
from scripts.experiments.trace_component import component


class SlideGauge(unittest.TestCase):
    def test_exact_endpoint(self):
        rng = np.random.default_rng(952)
        half = Fraction(1, 2)
        for i in range(50):
            axis = i % 3
            sides = {j: bool(i & (1 << j)) for j in range(3) if j != axis}
            shift = rng.integers(-100, 100, 3)
            size = int(rng.integers(1, 100))
            net = np.array(list(product(range(3), repeat=3)))
            net = np.roll(net, i//3, axis=1)*size+shift
            parent = dict(shape=[3]*3, degrees=[1]*3,
                          knots=[[[0, 1]]*2+[[1, 2]]+[[1, 1]]*2]*3,
                          controls=[[*map(int, p), 1] for p in net])
            step = Fraction(int(rng.integers(-9, 10)), 10)
            out = slide(parent, axis, half, step, sides)
            for row, x in zip(out["controls"], net):
                v = (np.roll(x-shift, -(i//3))//size)
                free = v[axis] == 1 and all(v[j] != (0 if high else 2)
                                            for j, high in sides.items())
                expected = list(map(int, x))
                if free:
                    expected[(axis+i//3) % 3] += size*step
                self.assertEqual([Fraction(n, row[3]) for n in row[:3]], expected)
        with self.assertRaises(ValueError):
            slide(parent, axis, half, Fraction(1), sides)
        parent["controls"][13][-1] = -1
        with self.assertRaises(ValueError):
            slide(parent, axis, half, half, sides)

    def test_transport(self):
        def face(name):
            return dict(parent=name, axis=2, domain=[[[0, 1], [1, 1]]]*2)
        link = dict(first=face("a"), second=face("b"),
                    orientation=dict(swap=True, flip_first=True, flip_second=False))
        body = dict(interfaces=[link], embedded_edges=[])
        self.assertEqual(component(body, "a", 0)["b"], (1, -1))
        self.assertEqual(component(body, "b", 1)["a"], (0, -1))
        link["first"]["domain"][0] = [[0, 1], [1, 2]]
        with self.assertRaises(ValueError):
            component(body, "a", 0)
        cells = [dict(domain=[[0, 1], [0, 1], z]) for z in ([0, .5], [.5, 1])]
        out = supports(cells, 2, .5, .9)
        self.assertEqual([c["domain"][2] for c in out], [[0, .9], [.9, 1]])
        self.assertEqual(cells[0]["domain"][2], [0, .5])

    def test_spacing(self):
        from scripts.experiments.trace_spacing import balance
        rng = np.random.default_rng(108)
        for k in range(50):
            line = np.zeros((1, 5, 3))
            line[0, :, k % 3] = [0, 1, 2, 4, 8]
            result = balance(line*int(rng.integers(1, 100))+rng.integers(-100, 100, 3))
            self.assertEqual(result["step"], .75)
            self.assertEqual(result["initial"], .25)
            self.assertEqual(result["balanced"], .5)
        with self.assertRaises(ValueError):
            balance(np.zeros((1, 5, 3)))
