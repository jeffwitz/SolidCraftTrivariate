"""Independent numerical identities; not claims of convergence."""

import unittest
import numpy as np
import scipy.sparse as sp
from model import shape, maps, gradient, grid
from elasticity import elastic, stress, vm
from thb import W, Y, local, patch, ny, material
from integrate import split


class ModelTests(unittest.TestCase):
    def test_constitutive_energy(self):
        rng = np.random.default_rng(548733)
        for _ in range(50):
            a = rng.normal(size=(11, 3))
            v = rng.normal(size=(11, 3))
            e = v.T @ a
            eps = (e + e.T) / 2
            target = (
                70000
                / (1 + 0.33)
                * ((eps**2).sum() + 0.33 / (1 - 0.66) * np.trace(eps) ** 2)
            )
            b = np.outer(a, a)
            for k in (elastic(b), material(sp.csr_matrix(b)).toarray()):
                np.testing.assert_allclose(
                    v.ravel() @ k @ v.ravel(), target, rtol=1e-12
                )
        self.assertAlmostEqual(vm(np.diag([0, 0, -1.0])), 1)
        self.assertAlmostEqual(vm(np.eye(3)), 0)
        np.testing.assert_allclose(stress(e - e.T), 0.0)

    def test_chart(self):
        rng = np.random.default_rng(12345)
        for typ in (40, 64):
            if typ == 64:
                p = grid(*[np.arange(4) / 3] * 3)
            else:
                p = (
                    np.array(
                        [
                            [i, j, k]
                            for i in range(4)
                            for j in range(i + 1)
                            for k in range(4)
                        ]
                    )
                    / 3
                )
            for _ in range(25):
                u = rng.random((8, 3))
                u[:, 1] *= u[:, 0]
                B = shape(u, typ)
                a = np.linalg.qr(rng.normal(size=(3, 3)))[0] * rng.uniform(0.5, 8)
                b = rng.normal(size=3)
                v = p @ a + b
                h = np.c_[v, np.ones(len(p))]
                x, J, w = maps(B, h)
                np.testing.assert_allclose(x, u @ a + b, atol=2e-13)
                np.testing.assert_allclose(
                    gradient(B, J, w, np.eye(typ)) @ v,
                    np.tile(np.eye(3), (8, 1, 1)),
                    atol=1e-12,
                )

    def test_thb(self):
        for b in (W, Y):
            t = np.linspace(b.t[0], b.t[-1], 301)
            idx, v, g = local(b, t)
            for j, o in enumerate([v, g]):
                np.testing.assert_allclose(
                    o, np.take_along_axis(b(t, j), idx, 1), atol=2e-14
                )
        prev = None
        for i, k in enumerate([16, 48, 80, 112]):
            q = patch(i).toarray()[::ny, ::ny]
            self.assertEqual(np.linalg.matrix_rank(q), k)
            if prev is not None:
                x = np.linalg.lstsq(q, prev, rcond=None)[0]
                np.testing.assert_allclose(q @ x, prev, atol=1e-12)
            prev = q
        # Open-square corrections and first jet vanish on the border.
        edge = prev.reshape(len(W.c), len(W.c), -1)
        for t in (0, 1):
            for j in (0, 1):
                np.testing.assert_allclose(
                    W([-6, 6], j) @ edge.swapaxes(t, 0).reshape(len(W.c), -1),
                    0,
                    atol=1e-14,
                )

    def test_split(self):
        w = np.array([1.0, 2.0, 3.0, 1.0])
        a = np.c_[np.arange(4) * w, w]
        for h in [a, a[::-1]]:
            _, x, m = split(h[None, :, :], np.arange(0, 3.01, 0.25), 4)
            self.assertAlmostEqual(m.sum(), 1.0)
            self.assertAlmostEqual(m @ (x**6), 1 / 7)


if __name__ == "__main__":
    unittest.main()
