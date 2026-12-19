"""Independent checks of periodic wrapping and the retained projected trace."""

import unittest
import numpy as np
from ring import chart, spaces, basis
from elastic import imposed, constraints


class RingTest(unittest.TestCase):
    def test_map(self):
        u = np.linspace(0, 1, 1001)
        z, du, dv = chart(4, u, 0)
        np.testing.assert_allclose((z.real / 4) ** 2 + z.imag**2, 1, rtol=0, atol=1e-14)
        self.assertTrue(((du.conj() * dv).imag < 0).all())
        for v in [0, 0.5, 1]:
            eps = 1e-7
            t = np.arange(4) / 4
            p, d, _ = chart(4, t, v)
            for h in [eps, -eps]:
                slope = (chart(4, (t + h) % 1, v)[0] - p) / h
                np.testing.assert_allclose(slope, d, rtol=1e-5, atol=1e-5)

    def test_nested_jets(self):
        rng = np.random.default_rng(42)
        u, v = rng.random((2, 256))
        u[:3] = [0, 0.5, 1]
        for blocked in (True, False):
            previous = None
            for areas, T, _, P in spaces(4, blocked):
                B = basis(areas[-1].shape, T, u, v)
                if previous is not None:
                    for x, y in zip(previous, B):
                        np.testing.assert_allclose((y @ P - x).toarray(), 0, atol=1e-11)
                previous = B

    def test_fixed_trace(self):
        values = imposed(4)
        u = np.linspace(0, 1, 123)
        ref = None
        for blocked in (True, False):
            for areas, T, active, _ in spaces(4, blocked):
                Q, U = constraints(active, values)
                B = basis(areas[-1].shape, T, u, np.ones_like(u))[0]
                self.assertLess(
                    np.max(abs((B @ Q[: len(active)]).data), initial=0), 1e-12
                )
                current = B @ U.reshape(2, -1).T
                if ref is None:
                    ref = current
                np.testing.assert_allclose(current, ref, rtol=0, atol=1e-14)


if __name__ == "__main__":
    unittest.main()
