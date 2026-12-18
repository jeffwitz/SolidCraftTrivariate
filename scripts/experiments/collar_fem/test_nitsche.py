"""Manufactured two-brick tests independent of the crossed geometry."""

import unittest
import numpy as np
import scipy.linalg as la
from model import quad
from elasticity import MU, LAM, vec
from nitsche import piece, constant, normal


def bricks(k, scale=1.0):
    g = np.linspace(0, 1, 4)
    u, v, w = np.meshgrid(g, g, g, indexing="ij")
    p = scale * np.stack((u, -w, v), axis=-1).reshape(-1, 3)
    t, weights = quad(6, 2)

    def cell(q):
        return np.arange(64), np.eye(64), np.c_[q, np.ones(64)]

    return (
        k,
        cell(p),
        np.insert(t, k, float(k == 2), axis=1),
        cell(p + scale * normal(k)),
        np.insert(t, k, float(k != 2), axis=1),
        weights * scale**2,
    )


def matrices(group):
    k, a, u, b, v, w = group
    ca = constant(a[2], {k: [(u, w)]}, 6)
    cb = constant(b[2], {k: [(v, w)]}, 6)
    ids, active, p, d, err, c = piece(*group, 64, ca, cb)
    assert err < 1e-12
    D = np.zeros((384, 384))
    P = np.zeros_like(D)
    D[np.ix_(vec(active), vec(ids))] = d
    P[np.ix_(vec(active), vec(active))] = np.kron(p, np.eye(3))
    return D + D.T, P, c


class TestNitsche(unittest.TestCase):
    def test_patch(self):
        # For a continuous affine displacement, interface forces must
        # cancel the two internal tractions from integration by parts.
        rng = np.random.default_rng(413)
        for k in (1, 2):
            group = bricks(k)
            D, P, c = matrices(group)
            pos = np.vstack([group[j][2][:, :3] for j in (1, 3)])
            n = np.array([0.0, -1.0, 0.0]) if k == 2 else np.array([0.0, 0.0, -1.0])
            for i in range(10):
                A = rng.normal(size=(3, 3))
                v = (pos @ A.T + rng.normal(size=3)).ravel()
                t = (MU * (A + A.T) + LAM * np.trace(A) * np.eye(3)) @ n
                force = (D @ v).reshape(-1, 3)
                expected = np.zeros_like(force)
                at = np.isclose(pos @ n, float(k == 2))
                expected[at] = -t / 16
                expected[64:] *= -1
                np.testing.assert_allclose(force, expected, rtol=0, atol=2e-9)
                self.assertLess(la.norm(P @ v), 1e-8)

    def test_jump(self):
        for k in (1, 2):
            g = bricks(k)
            D, P, c = matrices(g)
            # Relative translation: zero stress, nonzero stabilization.
            v = np.zeros(384)
            v[0:192:3] = 1
            self.assertAlmostEqual(v @ P @ v, c, places=7)
            self.assertAlmostEqual(v @ D @ v, 0.0, places=7)
            # Both traction terms in the symmetric form; shear sign.
            pos = np.vstack([g[j][2][:, :3] for j in (1, 3)])
            h = np.zeros_like(pos)
            h[:, 0] = -pos[:, 3 - k]
            self.assertAlmostEqual(
                (v + h.ravel()) @ D @ (v + h.ravel()), -2 * MU, places=7
            )

    def test_scaling(self):
        c = matrices(bricks(2))[2]
        self.assertAlmostEqual(matrices(bricks(2, 3))[2] * 3 / c, 1.0, places=10)
        k, a, u, b, v, w = bricks(1)
        with self.assertRaises(AssertionError):
            piece(k, (a[0], a[1], a[2][:, [0, 2, 1, 3]]), u, b, v, w, 64, c, c)
