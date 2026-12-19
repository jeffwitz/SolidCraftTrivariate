"""Independent monomial and interface checks on unaligned Hermite anchors."""

import unittest
from itertools import product
import numpy as np
from sympy import QQ
from full_jet_field import shapes
from jets import equations, eliminate, audit


class Jets(unittest.TestCase):
    def test_derivatives(self):
        box = np.array([[-2.0, 3.0], [1.0, 2.0], [0.0, 4.0]])
        p = np.random.default_rng(4791).uniform(box[:, 0], box[:, 1], size=(31, 3))
        nodes = [[(a, 0), (a, 1), (b, 0), (b, 1)] for a, b in box]
        v = np.stack(list(shapes(box, p)))
        # Use products of cubics with nonzero mixed derivatives.
        for r in range(4):
            c = np.array(
                [
                    np.prod(
                        [
                            r * x ** (r - 1) if d and r else (0 if d else x**r)
                            for x, d in t
                        ]
                    )
                    for t in product(*nodes)
                ]
            )
            np.testing.assert_allclose(v[0] @ c, p.prod(1) ** r, atol=2e-10)
            for k in range(3):
                np.testing.assert_allclose(
                    v[k + 1] @ c, r * p.prod(1) ** r / p[:, k], atol=2e-10
                )

    def test_pairs(self):
        rng = np.random.default_rng(187)
        for t in range(50):
            k = t % 3
            ends = [
                [
                    (QQ(int(a)), QQ(int(b)))
                    for a, b in zip(rng.integers(-9, 0, 3), rng.integers(1, 10, 3))
                ]
                for _ in range(2)
            ]
            plane = QQ(1, 2)
            free, N = eliminate(128, equations(ends, [(0, 1, k, plane)], set()))
            self.assertEqual(len(free), 96)
            T = np.array(
                [[float(N[i].get(j, 0)) for j in range(96)] for i in range(128)]
            )
            pts = rng.random((10, 3))
            pts[:, k] = float(plane)
            a, b = [
                np.stack(list(shapes(np.array(box, float), pts))) @ m
                for box, m in zip(ends, np.split(T, 2))
            ]
            np.testing.assert_allclose(a, b, rtol=0, atol=2e-10)

    def test_value_only_defect(self):
        ends = [
            [(QQ(i), QQ(i + 1)), (QQ.zero, QQ.one), (QQ.zero, QQ.one)] for i in (0, 1)
        ]
        joins = [(0, 1, 0, QQ.one)]
        free, N = eliminate(128, equations(ends, joins, set()))
        # Remove one normal-derivative jet, leaving the full value trace intact.
        N[48] = {}
        with self.assertRaisesRegex(ValueError, "jet residual"):
            audit(ends, joins, set(), free, N)


if __name__ == "__main__":
    unittest.main()
