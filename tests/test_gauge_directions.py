"""Compare signed components against independent dense constraint ranks."""
import unittest
import numpy as np
from scripts.experiments.gauge_directions import directions

UNIT = [[0, 1], [1, 1]]


def face(i, axis):
    return dict(parent=str(i), axis=axis, domain=[UNIT, UNIT])


def atlas(n):
    return dict(parents=[dict(id=str(i), degrees=[1]*3, knots=[UNIT[:1]*2+UNIT[1:]*2]*3)
                         for i in range(n)], boundary_regions=[], interfaces=[], embedded_edges=[])


class GaugeDirections(unittest.TestCase):
    def test_signed_kernel(self):
        rng = np.random.default_rng(814)
        for _ in range(50):
            n = int(rng.integers(3, 10))
            body = atlas(n)
            eye = np.eye(3*n)
            rows = []
            for i in range(n):
                j = (i+1) % n
                a, b = rng.integers(3, size=2)
                swap, x, y = rng.integers(2, size=3)
                body["interfaces"].append(dict(first=face(i, a), second=face(j, b),
                    orientation=dict(swap=swap, flip_first=x, flip_second=y)))
                left = np.delete(eye[3*i:3*i+3], a, axis=0)
                right = np.delete(eye[3*j:3*j+3], b, axis=0)
                rows.extend(left - np.diag([1-2*x, 1-2*y]) @ right[::1-2*swap])
            modes = list(directions(body))
            z = np.zeros((3*n, len(modes)))
            for k, mode in enumerate(modes):
                for (p, axis), sign in mode.items():
                    z[3*int(p)+axis, k] = sign
            self.assertEqual(len(modes), 3*n-np.linalg.matrix_rank(rows))
            np.testing.assert_array_equal(rows @ z, 0)
            self.assertEqual(np.linalg.matrix_rank(z), len(modes))

    def test_pins(self):
        body = atlas(2)
        link = dict(first=face(0, 2), second=face(1, 2),
                    orientation=dict(swap=True, flip_first=True, flip_second=False))
        body["interfaces"].append(link)
        link["first"]["domain"][0] = [[0, 1], [1, 2]]
        self.assertEqual(list(directions(body)),
                         [{("0", 1): 1, ("1", 0): 1}, {("0", 2): 1}, {("1", 2): 1}])
        body["parents"][1]["knots"][0] = [[0, 1]]*2+[[1, 2]]+[[1, 1]]*2
        self.assertEqual(len(list(directions(body))), 2)
        body["embedded_edges"].append({})
        with self.assertRaises(ValueError):
            list(directions(body))
