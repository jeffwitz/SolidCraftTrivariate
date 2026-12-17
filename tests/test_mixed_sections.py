"""Independent Cartesian powers, clipping events and equilibrium on a box."""

import unittest
from fractions import Fraction as Q
import numpy as np
from mixed_sections import level, read, events
from mixed_physical import grids, integrate, solve, mech, check_job


def box():
    row = np.array(
        [[0, Q(1, 3), Q(2, 3), 1], [0] * 4, [1] * 4, [0] * 4, [1] * 4], dtype=object
    )
    return dict(sections=[row], caps=[], origin=np.zeros(3), axes=np.eye(3), volume=1.0)


def job():
    return dict(
        supports=[dict(select=dict(feature="start"), components=[0, 1, 2])],
        loads=[dict(select=dict(feature="end"), vector_mpa=[0, 0, -1])],
        plan=dict(steps=[]),
        order=16,
        material=dict(young_mpa=100.0, poisson=0.0),
        formulation="displacement",
    )


class MixedSections(unittest.TestCase):
    def test_box_analytic(self):
        for local in [False, True]:
            model = box()
            g = grids(model, 4, local)
            for shortcut in [False, True]:
                M, F, info = integrate(model, g, shortcut)
                self.assertEqual(
                    info["certified_full"], info["leaves"] if shortcut else 0
                )
                self.assertAlmostEqual(info["area_mm2"], 1.0)
                for rows, mask in zip(M, g[1]):
                    powers = np.indices((5, 5, 5)) + 1
                    target = 1.0 / powers.prod(0).ravel() / mask.size
                    np.testing.assert_allclose(
                        rows, np.broadcast_to(target, rows.shape), rtol=1.0e-12
                    )
            s = solve(g, (M, F, info), job())
            self.assertAlmostEqual(s["strain_energy_n_mm"], 0.005)
            x = np.random.default_rng(4137).random((41, 3))
            u, tensor = mech.evaluator(s)(x, job()["material"])
            np.testing.assert_allclose(u, x * [0, 0, -0.01], atol=1e-11)
            np.testing.assert_allclose(
                tensor, np.broadcast_to(np.diag([0, 0, -1]), tensor.shape), atol=1e-10
            )

    def test_triangular_tip(self):
        # 0 <= z <= x. Integral of x^i y^j z^k over the triangular prism.
        m = box()
        m["sections"][0][4] = m["sections"][0][0]
        v, _, _, full = level(m, np.ones(3, int), np.zeros((1, 3), int))
        self.assertEqual(full, 0)
        i, j, k = np.indices((5, 5, 5))
        expected = 1.0 / ((k + 1) * (i + k + 2) * (j + 1))
        np.testing.assert_allclose(v.reshape(expected.shape), expected, rtol=1.0e-12)

    def test_quarter_circle_collar(self):
        from scipy.special import beta

        # Square base 2 x 1, height 1. The top right voxel is a quarter disk
        # extruded in y. Compare every local power to the analytic beta integral.
        m = box()
        m["sections"][0][0] *= 2
        m["caps"] = [np.array([Q(i) for i in [1, 2, 0, 2, 0, 1, 0, 1, 0, 1]])]
        n = np.array([2, 1, 2])
        M, F, _, _ = level(m, n, np.indices(n).reshape(3, -1).T)
        i, j, k = np.indices((5, 5, 5))
        expected = beta((i + 1) / 2, (k + 3) / 2) / (2 * (j + 1) * (k + 1))
        np.testing.assert_allclose(
            M[-1].reshape(expected.shape), expected, rtol=1.0e-12
        )
        self.assertAlmostEqual(F.sum(), 1.0)

    def test_multiple_crossings(self):
        # 1+10*(x-.2)*(x-.5)*(x-.8), in the cubic Bernstein basis.
        roots = sorted(events([0.2, 2.4, -0.4, 1.8]))
        np.testing.assert_allclose(roots, [0.2, 0.5, 0.8], atol=1.0e-12)

    def test_refusals(self):
        with self.assertRaises(ValueError):
            read(iter(["N 1 0 1 0 1 0 0 0 -1 0 0 0 1 0 0 0"]))
        bad = job()
        bad["loads"][0]["select"]["part"] = 1
        with self.assertRaises(ValueError):
            check_job(bad)
        m = box()
        m["volume"] = 0.9
        with self.assertRaises(ValueError):
            integrate(m, grids(m, 4, False))
