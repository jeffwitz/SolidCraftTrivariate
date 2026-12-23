"""Job-local SPD selection, reuse and conservative THB budget checks."""

from contextlib import redirect_stdout
from io import StringIO
from itertools import product
import os
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

import numpy as np
from scipy import sparse

# Discovery may already have loaded the experiment modules. The isolated
# native solver starts a fresh interpreter, not a copy of that search path.
scripts = Path(__file__).resolve().parents[1] / "scripts"
sys.path[:0] = [str(scripts), str(scripts / "experiments")]

import physical_adapt as ad
from physical_desktop import physical_environment
import physical_grid as pg
import physical_hierarchy as hi
import physical_thb as mech
import physical_thb_integration as rule
import sparse_spd as spd
from test_physical_thb import part
from test_physical_moments import HELPER


class Selection(unittest.TestCase):
    def test_isolated_probe_and_explicit_choice(self):
        env = dict(OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
        with (
            patch("physical_desktop.sys.platform", "linux"),
            patch("physical_desktop.subprocess.run") as probe,
        ):
            portable, _ = physical_environment(dict(env, SCT_THB_DIRECT="scipy"))
            self.assertEqual(portable["SCT_THB_DIRECT"], "scipy")
            probe.assert_not_called()
            for proc in (
                subprocess.CompletedProcess([], -11, "", ""),
                subprocess.CompletedProcess([], 0, "noise", "unexpected"),
            ):
                probe.return_value = proc
                fallback, message = physical_environment(env)
                self.assertEqual(fallback["SCT_THB_DIRECT"], "scipy")
                self.assertIn("unavailable", message)
                with self.assertRaisesRegex(ValueError, "unavailable"):
                    physical_environment(dict(env, SCT_THB_DIRECT="mkl"))
            probe.return_value = subprocess.CompletedProcess([], 0, "SCT-LP64-OK\n", "")
            selected, _ = physical_environment(dict(env, SCT_THB_THREADS="1"))
            self.assertEqual(selected["MKL_NUM_THREADS"], "1")
            self.assertEqual(selected["OPENBLAS_NUM_THREADS"], "1")
            self.assertEqual(selected["SCT_THB_DIRECT"], "mkl")
            with self.assertRaisesRegex(ValueError, "positive"):
                physical_environment(dict(env, SCT_THB_THREADS="0"))
            fallback, _ = physical_environment(dict(env, MKL_INTERFACE_LAYER="ILP64"))
            self.assertEqual(fallback["SCT_THB_DIRECT"], "scipy")
        with self.assertRaisesRegex(ValueError, "SCT_THB_DIRECT"):
            physical_environment(dict(env, SCT_THB_DIRECT="unknown"))

    def test_input_guards_and_no_numerical_retry(self):
        for matrix in (
            [[1.0, 1.0], [1.0, 2.0]],
            [[0.0, 1.0], [0.0, 2.0]],
            [[1.0, np.nan], [0.0, 2.0]],
            [[1.0, 1.0], [0.0, -1.0]],
        ):
            with self.assertRaises(ValueError):
                spd.validate(sparse.csr_matrix(matrix))
        with (
            patch.dict(os.environ, SCT_THB_DIRECT="mkl"),
            patch.object(spd, "Cholesky") as backend,
        ):
            backend.return_value.factorize.side_effect = ValueError("pivot")
            with self.assertRaisesRegex(ValueError, "pivot"), spd.Session() as session:
                session.solve(sparse.eye(3), np.ones(3))
            backend.return_value.close.assert_called_once()

    def test_reuse_identity_and_breakdown(self):
        a = sparse.csr_matrix([[2.0, -1.0], [-1.0, 2.0]])
        b = np.ones(2)
        ext = sparse.eye(2, format="csr")
        grid = object()
        with (
            patch.dict(os.environ, SCT_THB_DIRECT="mkl", SCT_THB_REUSE="symbolic"),
            patch.object(spd, "Cholesky", DenseFactor),
            spd.Session() as session,
        ):
            with redirect_stdout(StringIO()):
                session.solve(a, b, grid, ext)
                initial = session.solver
                np.testing.assert_allclose(session.solve(2 * a, b, grid, ext), b / 2)
                np.testing.assert_allclose(session.solve(2 * a, 2 * b, grid, ext), b)
                self.assertIs(initial, session.solver)
                self.assertEqual(initial.factors, 2)
                for operator, hierarchy, matrix in (
                    (a, grid, 2 * ext),
                    (a, object(), ext),
                    (sparse.eye(2), None, ext),
                ):
                    old = session.solver
                    session.solve(operator, b, hierarchy or session.space, matrix)
                    self.assertIsNone(old.matrix)
                    self.assertIsNot(old, session.solver)
        with self.assertRaisesRegex(ValueError, "curvature"):
            spd.corrected(-a, b, DenseFactor(), np.zeros(2))


class DenseFactor:
    def __init__(self):
        self.factors = 0
        self.matrix = sparse.eye(2, format="csr")

    def factorize(self, matrix):
        self.matrix = matrix
        self.factors += 1

    def solve(self, rhs, **kwargs):
        a = self.matrix.toarray()
        return np.linalg.solve(a + np.triu(a, 1).T, rhs)

    def close(self):
        self.matrix = None


@unittest.skipUnless(HELPER.is_file(), "build --example physical-grid-cells")
class PhysicalBound(unittest.TestCase):
    def test_uniform_and_partial_rules(self):
        for seed, moved in product(range(50), [False, True]):
            with self.subTest(seed=seed, moved=moved), redirect_stdout(StringIO()):
                body, raw, job, *_ = part(seed, moved)
                cells, frame = pg.prepare_grid(body, raw, job, 3, 10, 0.001)
                pilot = rule.pilot_geometry(cells[0], frame, None)
                v, _, jac = pg.basis(cells[0], pg.grid(*pilot[0]))
                np.testing.assert_array_equal(pilot[1], v @ cells[0]["field_xyz"])
                speed = frame["axes"].T @ jac / frame["h"][None, :, None]
                np.testing.assert_allclose(pilot[2], speed, atol=1e-12)
                ref, points = pg.moments(frame, cells, 10)
                moment, count = rule.uniform_moments(frame, cells, 10, HELPER)
                self.assertEqual(count, points)
                np.testing.assert_allclose(moment, ref, rtol=2e-11, atol=1e-13)
                base = np.ones(frame["n"], bool)
                band = base.copy()
                band[-1] = False
                masks = [base, hi.split(band, (2, 2, 2))]
                lay = hi.leaves(masks)
                lower = ad.budget_bound(cells, frame, masks, lay, 10, 1, HELPER, None)
                trans, sites = hi.transform(frame, masks, lay)
                ms, fs, _ = rule.integrate(
                    body, cells, frame, lay, job, 10, kernel=HELPER
                )
                mass, load = mech.support(frame, ms, fs, trans, lay["scales"])
                full = (
                    3
                    * mech.constraints(sites, mass, load, ad.SUPPORT_THRESHOLD).shape[1]
                )
                self.assertGreater(lower, 0)
                self.assertLessEqual(lower, full)
                self.assertEqual(
                    ad.budget_bound(
                        cells, frame, masks, lay, 10, 3 * len(sites), HELPER, None
                    ),
                    0,
                )

    def test_exact_budget_and_rejected_grid(self):
        body, cells, job, *_ = part(8, False, False)
        job["order"] = 10
        with redirect_stdout(StringIO()):

            def solve(limit):
                return ad.solve(body, cells, job, 3, 10, 2, limit, kernel=HELPER)

            deep = solve(90000)
            self.assertEqual(deep["thb"], solve(deep["free_dofs"])["thb"])
            cap = deep["thb_adaptivity"]["history"][0]["free_dofs"]
            limited = solve(cap)
            history = limited["thb_adaptivity"]["history"]
            self.assertEqual(limited["thb_adaptivity"]["stop"], "dof_budget")
            self.assertTrue(
                cap < history[0]["rejected_dof_lower_bound"] <= deep["free_dofs"]
            )
            self.assertEqual([x["order"] for x in history], [6, 10])
            with patch.object(ad, "budget_bound", return_value=cap):
                explicit = solve(cap)
            self.assertEqual(
                explicit["thb_adaptivity"]["history"][0]["rejected_dof_budget"],
                deep["free_dofs"],
            )
            np.testing.assert_allclose(
                limited["coefficients"], explicit["coefficients"], atol=1.0e-12
            )


class OptionalPardiso(unittest.TestCase):
    def test_seeded_direct_and_preconditioned(self):
        env, message = physical_environment(
            dict(os.environ, SCT_THB_DIRECT="auto", SCT_THB_THREADS="2")
        )
        if env["SCT_THB_DIRECT"] != "mkl":
            self.skipTest(message)
        # Isolate native libraries from the host test runner.
        subprocess.run([sys.executable, __file__], env=env, check=True)


if __name__ == "__main__":
    with redirect_stdout(StringIO()):
        for seed in range(50):
            rng = np.random.default_rng(seed)
            m = rng.normal(size=(20, 20))
            a = m.T @ m + np.eye(20)
            b = rng.normal(size=20)
            grid, ext = object(), sparse.eye(20)
            for mode in ("symbolic", "pcg"):
                with (
                    patch.dict(os.environ, SCT_THB_REUSE=mode),
                    spd.Session() as session,
                ):
                    for operator in (a, a + 0.01 * np.eye(20)):
                        x = session.solve(sparse.csr_matrix(operator), b, grid, ext)
                        np.testing.assert_allclose(
                            x, np.linalg.solve(operator, b), rtol=1e-9, atol=1e-11
                        )
