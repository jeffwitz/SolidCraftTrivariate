"""Adaptive physical splines. None of the tests consume a reference solve."""

from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
from itertools import product
import json
import unittest

import numpy as np
from test_physical_thb import part
from physical_adapt import solve, stop
import physical_hierarchy as hi
from physical_indicator import volume_residual, bulk_mark, sampler, estimate_uniform
from physical_thb import evaluator
from physical_grid import OFF


class MechanicalMarks(unittest.TestCase):
    def test_exact_balance_on_anisotropic_cell(self):
        h = np.array([0.5, 2.0, 3.0])
        mat = dict(young_mpa=300, poisson=0.25)
        mu, lam = 120.0, 120.0
        m = np.array([[h.prod() / np.prod(p) for p in product(range(1, 6), repeat=3)]])
        x = (OFF - 0.5) * h

        def residual(c):
            return volume_residual(c[None], h, m, mat)[0] / (h.min() ** 2 * h.prod())

        self.assertAlmostEqual(residual(x), 0.0)
        # u = (x²,0,0) and u = (xy,0,0) test both Navier operator terms.
        c = np.zeros_like(x)
        c[:, 0] = x[:, 0] ** 2 - h[0] ** 2 / 4
        self.assertAlmostEqual(residual(c), (2 * (lam + 2 * mu)) ** 2)
        c[:, 0] = x[:, 0] * x[:, 1]
        self.assertAlmostEqual(residual(c), (lam + mu) ** 2)

    def test_normalization_and_traction_rows(self):
        # u=(x^2,0,0), nu=0, E=1 on [0,2] x [0,1]^2. div(sigma)=2,
        # exact traction 4 at x=2. A mismatch of 3 affects only the last cell.
        frame = dict(n=np.array([2, 1, 1]), origin=np.zeros(3), axes=np.eye(3), h=np.ones(3))
        mat = dict(young_mpa=1.0, poisson=0.0)
        coef = np.zeros((36, 3))
        coef[:, 0] = np.repeat((np.arange(4) - 0.5)**2 - 0.25, 9)
        sol = dict(frame=frame, coefficients=coef, strain_energy_n_mm=16 / 3)
        m = np.array([[1 / np.prod(p) for p in product(range(1, 6), repeat=3)]] * 2)
        probes = np.array([[2, .5, .5, 1, 0, 0, 1, 1, 0, 0]])
        raw, _, log = estimate_uniform(frame, m, sol, probes, mat)
        np.testing.assert_allclose(raw, [4, 13])
        self.assertAlmostEqual(log["indicator"], np.sqrt(17 * 3 / 32))
        self.assertAlmostEqual(log["natural_squared"], 9)
        self.assertAlmostEqual(log["volume_squared"], 8)
        sampler(sol)
        for values in ([1], [0, 0], [1, -1], [np.nan, 0]):
            with self.assertRaises(ValueError):
                sampler(dict(sol, equilibrium_leaf=values))
        for energy in (0, -1, np.inf):
            with self.assertRaises(ValueError):
                estimate_uniform(frame, m, dict(sol, strain_energy_n_mm=energy), probes, mat)

    def test_marking_and_stop(self):
        np.testing.assert_array_equal(bulk_mark(np.array([1.0, 2.0, 2.0, 1.0])), [1, 2])
        self.assertEqual(len(bulk_mark(np.zeros(4))), 0)
        for eta in [np.array([np.nan]), np.array([-1.0])]:
            with self.assertRaises(ValueError):
                bulk_mark(eta)
        state = dict(
            indicator=0.02,
            displacement_change=0.001,
            energy_change=0.001,
            stress_change=0.01,
            peak_change=0.06,
        )
        self.assertEqual(stop(state, 1, 2, 2), "depth_limit")
        state["peak_change"] = 0.01
        self.assertEqual(stop(state, 1, 2, 2), "stable")

    def test_mixed_splits(self):
        n = np.array([6, 5, 4])
        model = dict(
            frame=dict(n=n, h=np.ones(3), axes=np.eye(3), origin=np.zeros(3)),
            thb_splits=[[1, 2, 2], [2, 2, 2]],
            thb=[],
        )
        a = np.zeros(n, bool)
        a[1:5, 1:4, :3] = True
        b = np.zeros((6, 10, 8), bool)
        b[1:4, 3:7, 1:5] = True
        model["thb"] = [np.flatnonzero(x).tolist() for x in (a, b)]
        masks = hi.unpack(n, model)
        matrices, points = hi.transform(model["frame"], masks, hi.leaves(masks))
        model["coefficients"] = points
        pts = np.random.default_rng(42).uniform(0, n, (500, 3))
        mat = dict(young_mpa=100, poisson=0.25)
        u, s = evaluator(model)(pts, mat)
        np.testing.assert_allclose(u, pts, atol=1.0e-12)
        np.testing.assert_allclose(
            s, np.broadcast_to(np.eye(3) * 200, s.shape), atol=1.0e-10
        )
        # General coefficients, two sides of a coarse/fine transition.
        model["coefficients"] = np.random.default_rng(15).normal(size=points.shape)
        u, s = evaluator(model)(
            np.array([[4 - 1.0e-10, 2.4, 1.3], [4 + 1.0e-10, 2.4, 1.3]]), mat
        )
        np.testing.assert_allclose(u[0], u[1], atol=1.0e-8)
        np.testing.assert_allclose(s[0], s[1], atol=1.0e-5)
        model["thb"][1] = [0]
        with self.assertRaises(ValueError):
            hi.unpack(n, model)

    def test_geometry_pilot(self):
        for seed in range(50):
            energies = []
            for move in [False, True]:
                with self.subTest(seed=seed, move=move), redirect_stdout(StringIO()):
                    b, c, j, origin, axes, size, a = part(seed, move, seed % 2 == 0)
                    j["order"] = 4
                    saved = deepcopy((b, c, j))
                    r = solve(b, c, j, 3, 4, 1, 90000)
                    log = r["thb_adaptivity"]["history"][-1]
                    self.assertEqual(log["indicator"], r["equilibrium_indicator"]["indicator"])
                    self.assertAlmostEqual(log["indicator"], np.linalg.norm(r["equilibrium_leaf"]))
                    sampler(r)
                    self.assertEqual(saved, (b, c, j))
                    self.assertLess(r["relative_residual"], 1.0e-8)
                    self.assertAlmostEqual(
                        r["volume_mm3"] / np.prod(size), 1 - a / 3, places=10
                    )
                    np.testing.assert_allclose(
                        r["reaction_force_n"],
                        np.prod(size[:2]) * axes[:, 2],
                        atol=1.0e-9,
                    )
                    energies.append(r["strain_energy_n_mm"] / np.prod(size))
                    ev = evaluator(json.loads(json.dumps(r)))
                    u, _ = ev(
                        origin + np.array([[0.2, 0.3, 0]]) * size @ axes.T,
                        j["material"],
                    )
                    np.testing.assert_allclose(u, 0, atol=1.0e-12)
            np.testing.assert_allclose(*energies, rtol=1.0e-8, atol=0)

    def test_loading_moves_marks_and_budget_is_hard(self):
        b, c, j, *_ = part(102, False, False)
        with redirect_stdout(StringIO()):
            a = solve(b, c, j, 3, 4, 2, 90000)
            self.assertEqual(a["thb_adaptivity"]["seed"], "spatial")
            j["loads"][0]["vector_mpa"] = [1.0, 0.0, 0.0]
            r = solve(b, c, j, 3, 4, 2, 90000)
            self.assertEqual(a["thb"][0], r["thb"][0])
            self.assertNotEqual(a["thb"][1], r["thb"][1])
            cap = r["thb_adaptivity"]["history"][0]["free_dofs"]
            trial = solve(b, c, j, 3, 4, 2, cap)
            self.assertEqual(trial["thb_adaptivity"]["stop"], "dof_budget")
            self.assertEqual(trial["free_dofs"], cap)
            self.assertEqual(trial["equilibrium_indicator"]["indicator"],
                             trial["thb_adaptivity"]["history"][-1]["indicator"])
            sampler(trial)
            self.assertEqual(trial["thb"], r["thb"][:1])
            for d, limit in [(1, cap - 1), (0, cap), (7, cap), (1, 0)]:
                with self.assertRaises(ValueError):
                    solve(b, c, j, 3, 4, d, limit)
