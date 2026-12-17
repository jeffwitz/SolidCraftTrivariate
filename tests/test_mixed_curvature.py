"""Analytic swept parabolic slot with split and unsplit material contacts."""

from contextlib import redirect_stdout
import copy
from fractions import Fraction as Q
import io
import os
import unittest

import numpy as np

import mixed_curvature as mc
from mixed_physical import integrate
from test_mixed_sections import box, job


def slot(a, reach, size=1, split=False):
    x = np.array([Q(i * size, 3) for i in range(4)], object)
    z = (
        np.array(
            [Q(1, 4) + a * t for t in (Q(1, 4), -Q(1, 12), -Q(1, 12), Q(1, 4))], object
        )
        * size
    )
    zero = np.full(4, Q(0), object)
    full = zero + size
    end = full * reach
    rows = [(x, zero, full, zero, z), (x, zero, full, full - z, full)]
    cuts = [end, (full + end) / 2, full] if split else [end, full]
    for b, c in zip(cuts, cuts[1:]):
        rows.append((x, b, c, z, full - z))
    return dict(
        sections=[np.stack(r) for r in rows],
        caps=[],
        origin=np.zeros(3),
        axes=np.eye(3),
        volume=float(size**3 * (1 - reach * (Q(1, 2) - a / 6))),
    )


def moved(a, b, scale, n):
    m = slot(a, b, scale, True)
    m["origin"] = np.array([2.0, -3.0, 5.0]) * scale
    m["axes"] = np.roll(np.eye(3), 1 + n % 2, axis=1)
    j = job()
    j["loads"][0]["vector_mpa"] = (m["axes"] @ np.array([0.0, 0.0, -1.0])).tolist()
    return m, j


class Curvature(unittest.TestCase):
    def test_seeded(self):
        rng = np.random.default_rng(814097)
        for i in range(50):
            a = Q(int(rng.integers(10, 48)), 100)
            reach = Q(int(rng.integers(30, 83)), 100)
            scale = int(rng.integers(2, 15))
            raw = slot(a, reach)
            other, j = moved(a, reach, scale, i)
            grids = []
            graded_grids = []
            for m, k in [(raw, 1), (other, scale)]:
                before = copy.deepcopy(m["sections"])
                f, r = mc.setup(m, 4, 3, 20000)
                self.assertEqual(len(list(mc.bends(m, f))), 2)
                np.testing.assert_allclose(r[:, 2], 0)
                np.testing.assert_allclose(r[:, 3], float(reach) * k)
                exact = (
                    2
                    * float(a)
                    / (1 + (2 * float(a) * (r[:, 0] / k - 0.5)) ** 2) ** 1.5
                )
                np.testing.assert_allclose(r[:, 4] * k, exact, rtol=2e-13)
                g, info = mc.plan(f, r, np.ones(len(r)), 3, 20000)
                self.assertEqual(info["levels"], 2 + int(exact.max() / 16 > 0.12))
                for u, v in zip(before, m["sections"], strict=True):
                    np.testing.assert_array_equal(u, v)
                grids.append(g)
                frame3, wall3 = mc.setup(m, 3, 4, 20000)
                graded, info = mc.plan(
                    frame3, wall3, np.ones(len(wall3)), 4, 20000, True
                )
                graded_grids.append(graded)
                self.assertLessEqual(info["site_bound"], 20000)
            for x, y in zip(graded_grids[0][1], graded_grids[1][1], strict=True):
                np.testing.assert_array_equal(x, y)
            for x, y in zip(grids[0][1], grids[1][1], strict=True):
                np.testing.assert_array_equal(x, y)
            if i >= 4 and os.environ.get("SCT_MIXED_T3") != "1":
                continue
            with redirect_stdout(io.StringIO()):
                sols = [
                    mc.solve(m, ctx, 3, 3, 20000, pilot=True)
                    for m, ctx in ((raw, job()), (other, j))
                ]
            for k, sol, ctx in zip((1, scale), sols, (job(), j), strict=True):
                self.assertIn("pilot", sol["automatic"])
                self.assertAlmostEqual(sol["volume_mm3"] / k**3, raw["volume"])
                self.assertAlmostEqual(sol["area_mm2"] / k**2, 1)
                np.testing.assert_allclose(
                    np.array(sol["reaction_force_n"]) / k**2,
                    -np.array(ctx["loads"][0]["vector_mpa"]),
                    atol=1e-10,
                )
            self.assertEqual(sols[0]["thb"], sols[1]["thb"])
            self.assertAlmostEqual(
                sols[0]["strain_energy_n_mm"],
                sols[1]["strain_energy_n_mm"] / scale**3,
                places=10,
            )
            xyz = rng.random((18, 3))
            xyz[:, 2] = 0
            u, _ = mc.mech.evaluator(sols[0])(xyz, job()["material"])
            np.testing.assert_allclose(u, 0, atol=1e-12)

    def test_active_budget(self):
        m = slot(Q(2, 5), Q(1, 2))
        with redirect_stdout(io.StringIO()):
            s = mc.solve(m, job(), 4, 5, 1700, graded=True)
        self.assertLessEqual(s["free_dofs"], 1700)
        self.assertAlmostEqual(s["volume_mm3"], m["volume"])
        self.assertEqual(s["automatic"]["mode"], "graded")
        self.assertLess(s["relative_residual"], 1e-8)

    def test_aggregate_moments(self):
        m = slot(Q(1, 3), Q(2, 3))
        f, r = mc.setup(m, 5, 4, 30000)
        g, info = mc.plan(f, r, np.ones(len(r)), 4, 30000)
        moment, _, stats = integrate(m, g, False, cancel=True)
        self.assertEqual(info["leaves"], stats["leaves"])
        # Symmetry about x=z=1/2 is independent of the Cartesian leaf allocation.
        for axis in (0, 2):
            first = 0
            for scale, rows, values in zip(
                g[2]["scales"], g[2]["rows"], moment, strict=True
            ):
                first += np.sum(
                    (rows[:, axis] * values[:, 0] + values[:, [25, 5, 1][axis]])
                    * f["h"][axis]
                    / scale[axis]
                )
            self.assertAlmostEqual(first, m["volume"] / 2, places=11)

    def test_hidden_and_invalid(self):
        with self.assertRaisesRegex(ValueError, "no wall refinement"):
            mc.solve(slot(Q(1, 10), Q(1, 2)), job(), 4, 3, 20000, graded=True)
        for m in (box(), slot(Q(-1, 4), Q(1, 2))):
            with self.assertRaisesRegex(ValueError, "no exposed"):
                mc.setup(m, 5, 4, 10000)
        m = slot(Q(1, 4), Q(1, 2))
        m["sections"].append(m["sections"][0])
        with self.assertRaisesRegex(ValueError, "incidence"):
            mc.setup(m, 5, 4, 10000)
        with self.assertRaisesRegex(ValueError, "invalid automatic"):
            mc.setup(m, 5, 7, 10000)
        with self.assertRaisesRegex(ValueError, "budget"):
            mc.solve(slot(Q(1, 4), Q(1, 2)), job(), 4, 3, 1)
