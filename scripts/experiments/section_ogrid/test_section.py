from fractions import Fraction as Q
import unittest
import numpy as np
from quality import prove, children, audit


def square():
    return np.array([[[Q(x), Q(y)] for y in range(2)] for x in range(2)], object)


class Checks(unittest.TestCase):
    def test_limit(self):
        a = square()
        a[:, :, 0] *= 50
        self.assertEqual(prove(a), "proved")
        a[1, :, 0] += Q(1, 10**18)
        self.assertEqual(prove(a), "uncapped")

    def test_zero_and_fold(self):
        a = square()
        a[1, 1] = a[1, 0]
        self.assertEqual(prove(a), "singular")
        self.assertEqual(prove(square()[::-1]), "invalid")

    def test_rotation(self):
        rng = np.random.default_rng(20261219)
        for _ in range(50):
            a = square()
            a[:, :, 0] *= int(rng.integers(1, 120))
            b = (a @ np.array([[3, 4], [-4, 3]], object)) + 111
            self.assertEqual(prove(a), prove(b))
            self.assertTrue(all(prove(c) == prove(a) for c in children(b)))

    def test_annulus(self):
        v = np.array(
            [[Q(1), Q(1)], [-Q(1), Q(1)], [-Q(1), -Q(1)], [Q(1), -Q(1)]], object
        )
        a = [np.stack([2 * v[[i - 1, i]], v[[i - 1, i]]], 1) for i in range(4)]
        m, _ = audit(a)
        self.assertAlmostEqual(m["area"], 12)
        self.assertEqual(m["states"], {"proved": 4})
