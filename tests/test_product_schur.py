"""Check the mixed border against independent primal condensation."""

from pathlib import Path
import sys
import unittest
import numpy as np
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/experiments"))
from product_schur import Schur


class BorderTests(unittest.TestCase):
    def test_seeded_condensation(self):
        random = np.random.default_rng(11604)
        for i in range(50):
            n = int(random.integers(10, 45))
            m = int(random.integers(2, 15))
            w = int(random.integers(1, n - 1))
            x = random.normal(size=(n, n))
            scale = 10 ** random.uniform(-2, 2, n)
            stiffness = (x.T @ x + np.eye(n)) * scale[:, None] * scale
            b = random.normal(size=(m, n)) * scale
            a = np.block([[stiffness, b.T], [b, -np.eye(m)]])
            rhs = random.normal(size=n + m)
            fit = Schur(sparse.csc_matrix(a), n, w)
            state = fit.solve(rhs)
            # Directly substitute the auxiliary equations into physical energy.
            energy = stiffness + b.T @ b
            u = np.linalg.solve(energy, rhs[:n] + b.T @ rhs[n:])
            exact = np.r_[u, b @ u - rhs[n:]]
            np.testing.assert_allclose(state, exact, rtol=1e-8, atol=1e-9)
            np.testing.assert_allclose(a @ state, rhs, rtol=1e-8, atol=1e-9)
            lift = np.vstack([-fit.z[: n - w], np.eye(w)]) @ fit.transform
            np.testing.assert_allclose(lift.T @ energy @ lift, np.eye(w), atol=1e-10)
            defect = (energy @ lift)[: n - w] / scale[: n - w, None]
            np.testing.assert_allclose(defect, 0, atol=1e-10)

    def test_refusals(self):
        a = sparse.eye(4, format="csc")
        for w in [0, -1, 4, 5]:
            with self.assertRaises(ValueError):
                Schur(a, 4, w)
        for d in [0.0, -1.0]:
            with self.assertRaises(ValueError):
                Schur(sparse.diags([1, 1, d], format="csc"), 3, 1)
        dup = np.eye(4)
        dup[2:, 2:] = 1
        with self.assertRaises(ValueError):
            Schur(sparse.csc_matrix(dup), 4, 2)

    def test_projected_force_and_reactions(self):
        from affine_mixed import project_mixed

        rng = np.random.default_rng(411)
        # One clamped scalar, one dependent trace and two protected columns.
        p = np.eye(8)[:, 1:]
        p[0] = 0
        p = np.vstack([p[:4], (p[2] + p[3]) / 2, p[4:]])
        t = np.kron(p, np.eye(3))
        c = rng.normal(size=(27, 27))
        k = c.T @ c + np.eye(27)
        force = rng.normal(size=27)
        a = rng.normal(size=(4, 9))
        b = np.kron(a, np.eye(3))
        mat = k + b.T @ b
        exact = t @ np.linalg.solve(t.T @ mat @ t, t.T @ force)
        res, u = project_mixed(
            sparse.csr_matrix(k),
            force,
            sparse.csr_matrix(p),
            [(np.arange(9), a)],
            1.0,
            base=7,
            border=6,
        )
        np.testing.assert_allclose(u, exact, atol=1e-11)
        np.testing.assert_allclose(
            res["reaction_force_n"],
            (mat @ exact - force).reshape(-1, 3)[:7].sum(0),
            atol=1e-11,
        )
        np.testing.assert_allclose(
            res["applied_force_n"], force.reshape(-1, 3)[:7].sum(0), atol=1e-11
        )
        self.assertAlmostEqual(res["internal_energy_n_mm"], force @ exact / 2)
        self.assertEqual(res["free_dofs"], 21)
        self.assertEqual(res["schur"]["border"], 6)
