"""Manufactured cubic sweeps: exact patch energy and independent projection."""

from itertools import product
import unittest
from unittest.mock import patch
import numpy as np
from src.exact.bernstein import Q
from domain import Mesh
from axial import Body, Trial
from axial_solve import assemble, surface, rule, conditioning
from axial_score import grade
from axial_jumps import diagnostics
from axial_read import locate
from elastic import apply
from maps import LAM, MU
from scipy import sparse


def stack(wedge, rng):
    # X=u+a u^3, Y an axis with unequal spacing, Z=v+bu, plus translation
    a = Q(int(rng.integers(1, 9)), 32)
    b = Q(int(rng.integers(-4, 5)), 8)
    shift = rng.integers(-3, 4, 3).tolist()
    lengths = [Q(int(z), 8) for z in rng.integers(4, 17, 3)]
    source = []
    y = Q(0)
    for i, h in enumerate(lengths):
        net = np.full((4, 2, 2, 4), Q(1), object)
        for j, k, d in product(range(4), range(2), range(2)):
            u = Q(j, 3)
            coords = np.array(
                [
                    u + a * (j == 3),
                    y + h * (1 - d if wedge else k),
                    Q(k if wedge else d) + b * u,
                ]
            )
            net[j, k, d, :3] = coords + shift
        high, low = (3, 4) if wedge else (3, 2)
        faces = {
            s: "free"
            for s in range(5 if wedge else 6)
            if not ((s == high and i < 2) or (s == low and i > 0))
        }
        source.append((i, net, wedge, faces, True))
        y += h
    # ∫(1+3a u²)(1-u)du for the triangle.
    return source, float(y * (Q(1, 2) + a / 4 if wedge else 1 + a))


def manufactured(records):
    with patch.object(Mesh, "load", return_value=Mesh(records)):
        return Body("test")


class AxialTests(unittest.TestCase):
    def test_seeded_projection(self):
        rng = np.random.default_rng(77403)
        for k in range(50):
            records, vol = stack(bool(k % 2), rng)
            body = manufactured(records)
            s = Trial(body, "1")
            b = Trial(body, "b")
            z = body.inject
            self.assertEqual(np.linalg.matrix_rank(z.toarray()), s.n)
            self.assertEqual(s.n, (6 if k % 2 else 9) * 5)
            u = rng.normal(size=(s.n, 3))
            v = z @ u
            K, _, info = assemble(s, 6, {})
            B, _, _ = assemble(b, 6, {})
            self.assertLess(info["affine_max"], 1e-10)
            self.assertAlmostEqual(info["volume"], vol, places=11)
            np.testing.assert_allclose(
                apply(K, u), z.T @ apply(B, v), atol=1.0e-8, rtol=1e-11
            )
            # Uniform dilatation: sigma=(2 mu+3 lambda)I.
            self.assertAlmostEqual(
                np.vdot(s.xyz, apply(K, s.xyz)) / (vol * (2 * MU + 3 * LAM)),
                3,
                places=10,
            )
            for pair in body.m.internal:
                traces = []
                for c, _, p in pair:
                    _, _, h, g, _ = surface(s, c, p, 5)
                    w = u[s.cols(c)]
                    traces.append(
                        np.concatenate([h @ w, (w.T @ g).reshape(len(h), -1)], axis=1)
                    )
                np.testing.assert_allclose(*traces, atol=1e-11, rtol=0)

    def test_wrong_lift(self):
        # A nodal C1 line is insufficient if one uses the unblended fit.
        rng = np.random.default_rng(506)
        body = manufactured(stack(True, rng)[0])
        s = Trial(body, "0")
        d = body.inject @ rng.normal(size=(body.inject.shape[1], 3))
        g = []
        for c, _, p in body.m.internal[0]:
            g.append(d[s.cols(c)].T @ surface(s, c, p, 5)[3])
        self.assertGreater(abs(g[0] - g[1]).max(), 1e-5)

    def test_constant_stress_energy(self):
        n = np.tile([0.0, 1.0, 0.0], (3, 1))
        g = np.zeros((2, 3, 2, 3, 3))
        g[0, :, :, 1, 1] = 1
        g[1] = -g[0]
        r, e = diagnostics(g, n)
        self.assertEqual(e, 0)
        np.testing.assert_allclose(r[:, :, 2], 0)
        np.testing.assert_allclose(r[:, :, 3], 2 * (2 * MU + LAM))
        g[0, :, :, 0, 0] = 1
        with self.assertRaises(ArithmeticError):
            diagnostics(g, n)

    def test_refusals(self):
        rng = np.random.default_rng(77403)
        parts, _ = stack(False, rng)
        body = manufactured(parts)
        with self.assertRaises(ValueError):
            Trial(body, "2")
        with self.assertRaises(ValueError):
            locate(body.m, np.array([[100.0, 99.0, 98.0]]))
        with self.assertRaises(ValueError):
            locate(body.m, np.array([parts[0][1][0, 0, 0, :3]], float))
        # Non-product chart, unchanged axial clock on the interior boundary.
        parts[0][1][1, 0, 0, 0] += Q(1, 100)
        with self.assertRaises(ValueError):
            manufactured(parts)
        self.assertEqual(body.inject.shape[1], 45)

    def test_grading(self):
        good = dict(tensor=0.05, vm=0.06)
        bad = dict(tensor=0.08, vm=0.06)
        self.assertEqual(grade(good, good, good), "pass")
        self.assertEqual(grade(good, bad, good), "fail")
        self.assertEqual(grade(bad, bad, good), "unresolved")

    def test_duffy_and_condition_estimate(self):
        for q in (4, 6):
            x, w = rule(True, q)
            self.assertAlmostEqual(w.sum(), 0.5)
            self.assertTrue(np.all(x[:, :2].sum(1) < 1))
            self.assertAlmostEqual(w @ (x[:, 0] * x[:, 1] * x[:, 2]), 1 / 48)
        d = np.array([2.0, 6.0, 3.0])
        a = sparse.diags(d, format="csr")

        class Diagonal:
            def solve(self, f):
                return f / d

        res = conditioning(a, Diagonal())
        self.assertAlmostEqual(res["raw"]["condition1"], 3)
        self.assertAlmostEqual(res["scaled"]["condition1"], 1)
