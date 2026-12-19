"""Check physical slope lifts on both sides of curved variable-depth layers."""

import unittest
import numpy as np
from paired import lifted


class Lift(unittest.TestCase):
    def test_derivative(self):
        # X=u, Z=v+u², Y=(w-end)*(-L(u,v)); use the analytic inverse
        # and a complex step to differentiate both trial functions in XYZ.
        rng = np.random.default_rng(358)
        for end in (0, 1):
            a, b, c = rng.uniform(1, 4, 3)
            u, v, w = rng.uniform(0, 1, (3, 60))
            w[:10] = end
            w[10:20] = 1 - end
            h = a + b * u + c * v
            t = np.column_stack([u, v, w])
            xyz = np.column_stack([u, -h * (w - end), v + u**2])
            J = np.zeros((len(t), 3, 3))
            J[:, 0, 0] = 1
            J[:, 2, 1] = 1
            J[:, 2, 0] = 2 * u
            J[:, 1, 0] = -b * (w - end)
            J[:, 1, 1] = -c * (w - end)
            J[:, 1, 2] = -h
            values = np.column_stack([u * v * v, v * v, 2 * u * v])[:, :, None]
            val, G = lifted(t, J, values, end)

            def exact(p):
                x, y, z = p.T
                V = z - x**2
                R = (2 * end - 1) * y / (a + b * x + c * V)
                return (x * V**2 * (1 - R) ** 2)[:, None] * np.column_stack(
                    [1 + 2 * R, y]
                )

            ref = np.stack(
                [exact(xyz + 1j * 1e-20 * e).imag / 1e-20 for e in np.eye(3)], axis=2
            )
            np.testing.assert_allclose(val, exact(xyz), atol=2e-14)
            np.testing.assert_allclose(G, ref, atol=2e-14)
            np.testing.assert_allclose(
                G[:10, 1],
                np.column_stack([np.zeros(10), values[:10, 0, 0], np.zeros(10)]),
                atol=2e-14,
            )
            np.testing.assert_array_equal(G[10:20], 0.0)
            np.testing.assert_array_equal(val[10:20], 0.0)


if __name__ == "__main__":
    unittest.main()
