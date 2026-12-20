"""Independent physical cubics and nested-energy tests on both topologies."""

import unittest
import numpy as np
from test_axial import stack, manufactured
from elastic import apply
from axial import Trial
from axial_solve import rule, assemble
from cubic import Cubic, transfers, controls, lines, extension
from src.exact.bernstein import Q
from maps import LAM, MU


class CubicTests(unittest.TestCase):
    def test_seeded_sweeps(self):
        rng = np.random.default_rng(954171)
        for k in range(50):
            record, vol = stack(bool(k % 2), rng)
            b = manufactured(record)
            bc, one_s, sc = transfers(b)
            coarse = Trial(b, "b"), Trial(b, "1")
            c, s = Cubic(b, "c"), Cubic(b, "s")
            ids, full, _, _, _ = lines(b)
            self.assertEqual(c.n, 10 * len(ids))
            self.assertEqual(s.n, 8 * len(ids))
            matrices = {}
            for field in (*coarse, c, s):
                K, _, geo = assemble(field, 5, {})
                matrices[field] = K
                self.assertAlmostEqual(geo["volume"], vol, places=11)
                self.assertLess(geo["affine_max"], 1.0e-10)
                self.assertAlmostEqual(
                    np.vdot(field.xyz, apply(K, field.xyz))
                    / (vol * (2 * MU + 3 * LAM)),
                    3,
                    places=10,
                )
            for a, z, larger in ((coarse[0], bc, c), (coarse[1], one_s, s), (s, sc, c)):
                self.assertEqual(np.linalg.matrix_rank(z.toarray()), a.n)
                x = rng.normal(size=(a.n, 3))
                np.testing.assert_allclose(
                    apply(matrices[a], x),
                    z.T @ apply(matrices[larger], z @ x),
                    rtol=1.0e-10,
                    atol=2.0e-8,
                )
            # Independently prescribe y³, with exact cubic controls a³,a²b,ab²,b³.
            y = b.nodes[ids, 1]
            lo, hi = y[:, :, 0], y[:, :, 2]
            coeff = np.column_stack(
                [
                    np.stack([lo**3, lo * lo * hi, lo * hi * hi], axis=-1).reshape(
                        len(ids), -1
                    ),
                    hi[:, -1] ** 3,
                ]
            )
            d = np.zeros(c.n)
            d[full] = coeff
            retain = np.ones(c.n, bool)
            retain[ids[:, 1:, 0]] = False
            np.testing.assert_allclose(sc @ d[retain], d, atol=1e-12)
            for f, w in [(c, d), (s, d[retain])]:
                self.assertEqual(np.linalg.matrix_rank(f.inject.toarray()), f.n)
                for cell in b.m.cells:
                    r, _ = rule(cell.prism, 3)
                    x, _, u, g = f.evaluate(cell, r)
                    v = w[f.cols(cell)]
                    np.testing.assert_allclose(u @ v, x[:, 1] ** 3, atol=1e-11, rtol=0)
                    np.testing.assert_allclose(
                        v @ g,
                        3 * x[:, 1, None] ** 2 * [0.0, 1.0, 0.0],
                        atol=1e-10,
                        rtol=0,
                    )

    def test_refusal(self):
        with self.assertRaises(ValueError):
            controls([Q(1), Q(0)], True)
        b = manufactured(stack(False, np.random.default_rng(4931))[0])
        c = b.m.cells[0]
        v = c.ids.copy()
        with self.assertRaises(ValueError):
            extension(c, {v[1]: (v[0], -1, 0)})
        with self.assertRaises(ValueError):
            extension(c, {v[1]: (v[0], v[4], 0)})
        with self.assertRaises(ValueError):
            Cubic(b, "b")
        np.testing.assert_array_equal(v, c.ids)


class DiscriminationTests(unittest.TestCase):
    def test_direction_is_not_separation(self):
        from cubic_score import signal

        def pair(a, b):
            return {"N0": {"tensor": a}, "N1": {"tensor": b}}

        ref = pair(0.06, 0.05)
        weak = signal(pair(0.04, 0.045), ref, 0.01)
        self.assertTrue(weak["stable"])
        self.assertFalse(weak["clear"])
        self.assertFalse(signal(pair(0.07, 0.025), ref, 0.01)["stable"])
        self.assertTrue(signal(pair(0.05, 0.025), ref, 0.01)["clear"])
        self.assertFalse(signal(ref, ref, 0.01)["clear"])

    def test_no_backfill(self):
        from cubic_score import grade

        row = dict(tensor=0.013, vm=0.01)
        self.assertEqual(grade(dict(tensor=0.05001), row, row), "unresolved")
        self.assertEqual(grade(dict(tensor=0.05), row, row), "pass")
        for field in row:
            self.assertEqual(
                grade(dict(tensor=0.05), {**row, field: row[field] + 0.02001}, row),
                "fail",
            )
