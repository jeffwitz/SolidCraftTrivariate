"""Independent cylindrical sector oracle with rational tensor displacements."""

import unittest
from itertools import product

import numpy as np
from scripts.native_analysis.sample_nodal_fields import evaluate


class LocalWeight(unittest.TestCase):
    def test_affine_on_rational_sector(self):
        rng = np.random.default_rng(3581)
        material = dict(young_mpa=80.0, poisson=0.25)
        points = rng.uniform(0.01, 0.99, (17, 3))
        for i in range(50):
            # X = (r*(1-t*t), 2*r*t, z*(1+t*t))/(1+t*t)
            offset = rng.integers(-20, 20, 3)
            scale = int(rng.integers(1, 10))

            def place(v):
                return offset + scale * np.roll(v, i % 3, axis=-1)

            net = []
            for r, k, z in product([1, 2], range(3), [0, 1]):
                w = [1, 1, 2][k]
                xyz = place(np.array([[r, 0, z], [r, r, z], [0, r, z]])[k])
                net.append([*(xyz * w), w])
            parent = dict(
                degrees=[1, 2, 1],
                shape=[2, 3, 2],
                controls=net,
                knots=[[[0, 1]] * n + [[1, 1]] * n for n in [2, 3, 2]],
            )

            def exact(q):
                r, t, z = q.T
                return place(
                    np.stack(
                        [
                            (1 + r) * (1 - t * t) / (1 + t * t),
                            (1 + r) * 2 * t / (1 + t * t),
                            z,
                        ],
                        axis=1,
                    )
                )

            grid = np.array(list(product([0.0, 0.5, 1.0], repeat=3)))
            weights = 1 + grid[:, 1] ** 2
            g = rng.normal(size=(3, 3))
            if i % 2:
                g -= g.T.copy()
            cell = dict(domain=[[0, 1]] * 3, u_mm=exact(grid) @ g.T)
            x, u, s, _ = evaluate(
                parent,
                cell,
                points,
                material,
                stresses=True,
                point_cloud=True,
                trace=True,
                field_weights=weights,
            )
            np.testing.assert_allclose(x, exact(points), atol=1e-12)
            np.testing.assert_allclose(u, x @ g.T, atol=1e-12)
            expected = 32 * (g + g.T) + 32 * np.trace(g) * np.eye(3)
            np.testing.assert_allclose(
                s, np.broadcast_to(expected, s.shape), atol=1e-10
            )
        with self.assertRaises(ValueError):
            evaluate(
                parent,
                cell,
                points,
                material,
                stresses=True,
                point_cloud=True,
                trace=True,
                field_weights=-weights,
            )
