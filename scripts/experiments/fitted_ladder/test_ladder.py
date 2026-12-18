"""Polynomial and rational oracles independent of the extraction at test."""

from types import SimpleNamespace
import unittest
import numpy as np
from scipy.special import comb
from space import build, lattice
from traces import at, internal, jumps
from solve import assemble
from model import quad


def cell(xyz):
    return (np.arange(len(xyz)), np.diag(xyz[:, 3]), xyz)


def cartesian(prism):
    k = np.arange(4) / 3
    if not prism:
        return np.array(np.meshgrid(k, k, k, indexing="ij")).reshape(3, -1).T
    return np.array([[i / 3, j / 3, z] for i, j in lattice(3) for z in k])


def simple(prism, graded, xyz):
    return SimpleNamespace(
        cells=[cell(xyz)],
        right=set(),
        faces=[],
        groups={(0, k): (prism and k < 2, True, graded) for k in range(3)},
        caps=[[(2, 0, False), (2, 1, True)]],
    )


def bernstein(t):
    j = np.arange(4)
    t = t[:, None]
    return comb(3, j) * t**j * (1 - t) ** (3 - j)


def oracle(prism, t):
    x, y, z = t.T
    if prism:
        b = np.array(
            [
                comb(3, i) * comb(i, j) * (1 - x) ** (3 - i) * (x - y) ** (i - j) * y**j
                for i, j in lattice(3)
            ]
        ).T
    else:
        b = (bernstein(x)[:, :, None] * bernstein(y)[:, None, :]).reshape(len(x), -1)
    return (b[:, :, None] * bernstein(z)[:, None, :]).reshape(len(x), -1)


class Restriction(unittest.TestCase):
    def test_random_weights(self):
        rng = np.random.default_rng(572933)
        for i in range(50):
            prism = bool(i % 2)
            p = cartesian(prism)
            w = rng.uniform(0.8, 1.2, size=len(p))
            t = rng.uniform(0.001, 0.999, (50, 3))
            if prism:
                t[:, 1] *= t[:, 0]
            p = p[:, np.roll(np.arange(3), i % 3)] * rng.uniform(0.1, 10) + rng.normal(
                size=3
            )
            h = np.c_[p * w[:, None], w]
            m = simple(prism, True, h)
            bw = oracle(prism, t) * w
            expected = bw @ p / bw.sum(1, keepdims=True)
            for level in (1, 2, 3, 4):
                n, c = build(m, level)
                x, s, v = at(c[0], t, n[:, :3] / n[:, 3:])
                np.testing.assert_allclose(x, expected, rtol=0, atol=1e-12)
                np.testing.assert_allclose(v, x, atol=1e-12)
                np.testing.assert_allclose(
                    s,
                    np.repeat([np.eye(3) * 70000 / (1 - 2 * 0.33)], len(s), axis=0),
                    atol=1e-6,
                )

    def test_uniform_box_bending_and_flux(self):
        p = cartesian(False)
        m = simple(False, False, np.c_[p, np.ones(len(p))])
        nodes, charts = build(m, 3)
        cells = list(charts[0].values())
        K, B, F, V, _ = assemble(m, nodes, cells, 6, charts)
        self.assertAlmostEqual(V, 1)
        self.assertAlmostEqual(F.sum(), -1)
        np.testing.assert_array_equal(B, nodes[:, 2] == 0)
        a = nodes[:, :3]
        u = np.column_stack((-a[:, 2] * a[:, 0], np.zeros(len(a)), np.zeros(len(a))))
        # For w=x^2/2 use the B-spline blossom at the second elementary symmetric mean.
        knots = [0, 0, 0, 0, 0.5, 1, 1, 1, 1]
        terms = []
        for i in range(5):
            x, y, z = knots[i + 1 : i + 4]
            terms.append((x * y + y * z + z * x) / 6)
        u[:, 2] = np.repeat(terms, 25)
        # epsilon_xx=-z, all other symmetric derivatives zero
        self.assertAlmostEqual(
            u.ravel() @ K @ u.ravel(),
            70000 * (1 - 0.33) / ((1 + 0.33) * (1 - 2 * 0.33) * 3),
            places=7,
        )
        u[:, 0] += 2 * a[:, 1]
        u[:, 1] -= 2 * a[:, 0]
        u += np.array([3, -2, 7])
        self.assertAlmostEqual(
            u.ravel() @ K @ u.ravel(),
            70000 * (1 - 0.33) / ((1 + 0.33) * (1 - 2 * 0.33) * 3),
            places=6,
        )

    def test_trace_glue_needs_topology_and_does_not_glue_derivatives(self):
        p = cartesian(False)
        first = np.c_[p, np.ones(len(p))]
        second = first.copy()
        second[:, 0] += 1
        m = simple(False, False, first)
        m.cells.append(cell(second))
        m.groups.update({(1, k): (False, True, False) for k in range(3)})
        # Even coincident coordinates should not create a contact.
        detached, _ = build(m, 3)
        self.assertEqual(len(detached), 2 * 5**3)
        m.faces = [(0, 1, 0)]
        nodes, charts = build(m, 3)
        self.assertEqual(len(nodes), len(detached) - 5**2)
        # ux = max(x-1,0): continuous values, unit normal strain jump.
        u = np.zeros_like(nodes[:, :3])
        u[:, 0] = np.maximum(nodes[:, 0] - 1, 0)
        a, b = jumps(m, charts, u)
        self.assertAlmostEqual(
            a[0, 1], 70000 * (1 - 0.33) / ((1 + 0.33) * (1 - 2 * 0.33)), places=7
        )
        self.assertLess(a[0, 3], 1e-14)
        self.assertLess(b[:, 0].max(), 1e-7)

    def test_prism_internal(self):
        p = cartesian(True)
        m = simple(True, False, np.c_[p, np.ones(len(p))])
        n, c = build(m, 3)
        j = np.array(list(internal(c[0], n[:, :3], *quad(4, 2))))
        self.assertEqual(len(j), 10)
        self.assertLess(j[:, :2].max(), 1e-7)
        self.assertLess(j[:, 2:4].max(), 1e-12)


if __name__ == "__main__":
    unittest.main()
