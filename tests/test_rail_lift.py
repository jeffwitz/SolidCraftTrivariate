"""Rail identities on arbitrary nodal data, oriented and scaled frames."""

from itertools import product
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/experiments"))
from check_rail_lift import correction


class Lift(unittest.TestCase):
    def test_derivative_identity(self):
        rng = np.random.default_rng(4307)
        nodes = np.array(list(product([0.0, 0.5, 1.0], repeat=3)))
        for i in range(50):
            a, b = i % 3, (i + 1) % 3
            hi, hj = bool(i & 1), bool(i & 2)
            line = 3 - a - b
            p = rng.normal(size=4)
            data = rng.normal(size=(3, 3, 3, 3)) * rng.integers(1, 10) + rng.normal(
                size=3
            )
            c = dict(rails=[[(a, hi), (b, hj)]], u_mm=data)
            np.testing.assert_array_equal(correction(c, [0, *p], nodes)[0], 0)
            x = rng.random((11, 3))
            x[:, a] = hi
            x[:, b] = hj
            _, g = correction(c, [0, *p], x)
            data = data.transpose(line, a, b, 3)[
                :, :: -1 if hi else 1, :: -1 if hj else 1
            ]
            t = x[:, line]
            l = np.stack(
                [(1 - t) * (1 - 2 * t), 4 * t * (1 - t), t * (2 * t - 1)], axis=1
            )
            da = l @ np.einsum("j,ijk->ik", [-3, 4, -1], data[:, :, 0])
            db = l @ np.einsum("j,ijk->ik", [-2, 2.5, -0.5], data[:, 0])
            np.testing.assert_allclose(
                da + (1 - 2 * hi) * g[:, :, a],
                np.polyval(p[::-1], t)[:, None] * db,
                atol=1e-10,
            )
            np.testing.assert_array_equal(g[:, :, b], 0)
            for taper in [-1, 1]:
                face = rng.random((7, 3))
                face[:, line] = int(taper > 0)
                np.testing.assert_allclose(
                    correction(c, [taper, *p], face)[0], 0, atol=1e-10
                )
