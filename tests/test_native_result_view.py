"""Oracles for Q2 visualization with rigidly oriented, nonuniform study data."""
from itertools import product
from pathlib import Path
import random
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from native_analysis.sample_nodal_fields import evaluate


class NativeFields(unittest.TestCase):
    def test_point_stress_varies_within_cell(self):
        knots = [[[0, 1], [0, 1], [1, 1], [1, 1]]] * 3
        parent = dict(knots=knots, degrees=[1]*3, shape=[2]*3,
                      controls=[[*p, 1] for p in product((0., 1.), repeat=3)])
        cell = dict(domain=[[0, 1]]*3, u_mm=[[x*x, 0, 0]
                    for x, y, z in product((0., .5, 1.), repeat=3)])
        samples = np.array([[0., 0., 1.], [.25, .75, .5], [1., 1., 0.]])
        eps, sig, vm = evaluate(parent, cell, samples, {"young_mpa": 10., "poisson": 0.},
                                stresses=True, point_cloud=True)
        np.testing.assert_allclose(eps[:, 0, 0], 2*samples[:, 0])
        np.testing.assert_allclose(sig[:, 0, 0], 20*samples[:, 0])
        np.testing.assert_allclose(vm, 20*samples[:, 0])

    def test_seeded_affine_fields(self):
        random_values = random.Random(57031)
        knots = [[[0, 1], [0, 1], [1, 1], [1, 1]]] * 3
        material = {"young_mpa": 79001., "poisson": .29}
        for case in range(50):
            scales = [random_values.uniform(.1, 5) for _ in range(3)]
            axes = np.roll(np.diag(scales), case % 3, axis=0)
            offset = np.array([random_values.uniform(-10, 10) for _ in range(3)])
            gradient = np.array([[random_values.uniform(-.01, .01) for _ in range(3)] for _ in range(3)])
            def xyz(t):
                return axes @ t + offset
            net = [[*xyz(t), 1] for t in product((0., 1.), repeat=3)]
            parent = dict(knots=knots, degrees=[1, 1, 1], shape=[2, 2, 2], controls=net)
            cell = dict(domain=[[0, 1]]*3, u_mm=[gradient @ xyz(t) for t in product((0., .5, 1.), repeat=3)])
            interior = np.array([.15, .55, .81])
            positions, disp = evaluate(parent, cell, interior, material, stresses=False)
            np.testing.assert_allclose(disp, positions @ gradient.T, atol=1e-14)
            strain, stress, vm = evaluate(parent, cell, interior, material, stresses=True)
            eps = (gradient + gradient.T)/2
            E, nu = material.values()
            isotropic = E/(1+nu)*(eps + np.eye(3)*nu*np.trace(eps)/(1-2*nu))
            np.testing.assert_allclose(strain - eps, 0, atol=1e-14)
            np.testing.assert_allclose(stress - isotropic, 0, atol=1e-9)
            np.testing.assert_allclose(vm**2, 1.5*np.sum((isotropic-np.eye(3)*np.trace(isotropic)/3)**2),
                                       rtol=1e-11)
        with self.assertRaisesRegex(ValueError, "strictly inside"):
            evaluate(parent, cell, np.array([0., .5]), material, stresses=True)


if __name__ == "__main__":
    unittest.main()
