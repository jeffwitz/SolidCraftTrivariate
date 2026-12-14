"""Desktop recovery must differentiate the enriched displacement."""

from itertools import product
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from native_analysis.sample_nodal_fields import evaluate


class Display(unittest.TestCase):
    def test_derivatives(self):
        rng = np.random.default_rng(945)
        mat = dict(young_mpa=1, poisson=0)
        for k in range(50):
            scale = rng.uniform(1, 10)
            origin = rng.uniform(-5, 5, 3)
            p = dict(
                shape=[2] * 3,
                degrees=[1] * 3,
                knots=[[[0, 1]] * 2 + [[1, 1]] * 2] * 3,
                controls=[
                    [*(origin + scale * np.array(t)), 1]
                    for t in product([0, 1], repeat=3)
                ],
            )
            a, b = k % 3, (k + 1) % 3
            c = dict(
                domain=[[0, 1]] * 3,
                u_mm=rng.normal(size=(27, 3)),
                field_weights=[
                    1 + (1 - t[b]) ** 2 for t in product([0, 0.5, 1], repeat=3)
                ],
                rails=[[[a, False], [b, False]]],
                rail_coefficients=[1, 1, 0, 0, 0, 0],
            )
            x = rng.uniform(0.1, 0.9, (5, 3))

            def u(t):
                return evaluate(p, c, t, mat, stresses=False, point_cloud=True)[1]

            eps = evaluate(p, c, x, mat, stresses=True, point_cloud=True)[0]
            du = np.stack(
                [(u(x + h) - u(x - h)) / (2e-6 * scale) for h in np.eye(3) * 1e-6],
                axis=-1,
            )
            np.testing.assert_allclose(eps, (du + du.swapaxes(-1, -2)) / 2, atol=2e-8)
