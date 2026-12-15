"""Terminal integration, budget recovery and predictive THB schedules."""

from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
import unittest
from unittest.mock import patch

import numpy as np
from test_physical_thb import part
import physical_adapt as ad
import physical_hierarchy as hi


def bend(seed, move):
    # A shorter extrusion section increases dimensionless curvature.
    b, c, j, origin, axes, size, _ = part(seed, move)
    size[2] = 0.65 * min(size[:2])
    a = np.random.default_rng(seed + 500).uniform(0.65, 0.83)
    for i, control in enumerate(b["parents"][0]["controls"]):
        z = i % 3
        point = [1 if i >= 6 else a * (z == 1), i // 3 % 2, z / 2]
        control[:3] = (origin + axes @ (size * point)).tolist()
    j["order"] = 8
    return b, c, j, size, a


def run(case, depth, schedule="adaptive", cap=90000):
    b, c, j, *_ = case
    with redirect_stdout(StringIO()):
        return ad.solve(b, c, j, 3, j["order"], depth, cap, schedule=schedule)


def history(result):
    return result["thb_adaptivity"]["history"]


class Schedule(unittest.TestCase):
    def test_terminal_solve_matches_order_check(self):
        for notch in (False, True):
            case = part(8, False, notch)
            case[2]["order"] = 8
            for depth in (1, 2):
                direct = run(case, depth)
                check = run(case, depth, "check-order")
                self.assertEqual(len(history(direct)) + 1, len(history(check)))
                self.assertEqual(history(direct)[-1]["check"], "terminal_order")
                self.assertEqual(history(check)[-1]["check"], "requested_order")
                self.assertEqual(history(check)[-2]["order"], 6)
                for key in ("free_dofs", "thb", "thb_splits", "samples", "order"):
                    self.assertEqual(direct[key], check[key])
                np.testing.assert_allclose(
                    direct["coefficients"], check["coefficients"], atol=1e-12
                )

    def test_order_and_budget(self):
        case = part(102, False, False)
        for q in (4, 6):
            case[2]["order"] = q
            for schedule in ("adaptive", "predict", "check-order"):
                r = run(case, 1, schedule)
                self.assertEqual([x["order"] for x in history(r)], [q])
                self.assertFalse(r["thb_adaptivity"]["predicted"])
        case[2]["order"] = 8
        fine = run(case, 2)
        cap = history(fine)[0]["free_dofs"]
        limited = run(case, 2, cap=cap)
        self.assertEqual(limited["thb_adaptivity"]["stop"], "dof_budget")
        self.assertEqual([x["order"] for x in history(limited)], [6, 8])
        self.assertEqual(history(limited)[0]["rejected_dof_budget"], fine["free_dofs"])
        self.assertEqual(limited["thb"], fine["thb"][:1])
        self.assertLessEqual(limited["free_dofs"], cap)
        with self.assertRaisesRegex(ValueError, "schedule"):
            run(case, 2, "invalid")
        with self.assertRaisesRegex(ValueError, "initial THB dof_budget"):
            run(case, 1, cap=1)

    def test_early_stop_still_checks_order(self):
        case = part(123, False, False)
        case[2]["order"] = 7
        original = ad.estimate

        def indicator(*args):
            eta, fields, stats = original(*args)
            stats["indicator"] = 0 if args[4]["order"] == 6 else 1
            return eta, fields, stats

        with patch.object(ad, "estimate", indicator):
            result = run(case, 3)
        self.assertEqual([x["order"] for x in history(result)], [6, 7])
        self.assertEqual(result["thb_adaptivity"]["stop"], "order_sensitive")
        self.assertEqual(ad.terminal(4, 3, 5), "pass_limit")
        self.assertIsNone(ad.terminal(3, 3, 5))

    def test_predictor_sweep_and_transforms(self):
        for seed in range(50):
            expected = None
            for move in (False, True):
                with self.subTest(seed=seed, move=move):
                    b, raw, j, _, _ = bend(seed, move)
                    old = deepcopy((b, raw, j))
                    cells, frame = ad.mech.pg.prepare_grid(b, raw, j, 3, 8, 0.001)
                    base, curved, _ = ad.initial(b, cells, j, frame, 4, predict=True)
                    masks = ad.predicted_seed(base, curved, 4)
                    self.assertIsNotNone(masks)
                    self.assertEqual(len(masks), 4)
                    lay = hi.leaves(masks)
                    eta = np.random.default_rng(seed).random(len(lay["levels"]))
                    proposal, _ = ad.expand(masks, lay, eta, curved, 4, transverse=4)
                    self.assertEqual(len(proposal), 5)
                    for i, a in enumerate(proposal):
                        self.assertTrue(np.all(a[:, curved[i]]))
                        if i:
                            self.assertTrue(
                                np.all(hi.parents(a, [1, 2, 2]) <= proposal[i - 1])
                            )
                    if expected is not None:
                        for first, second in zip(expected, proposal):
                            np.testing.assert_array_equal(first, second)
                    expected = proposal
                    self.assertEqual((b, raw, j), old)

    def test_predictor_equilibrium_and_fallback(self):
        energies = []
        for move in (False, True):
            case = bend(13, move)
            r = run(case, 4, "predict")
            self.assertTrue(r["thb_adaptivity"]["predicted"])
            self.assertEqual(
                [(h["depth"], h["order"]) for h in history(r)], [(3, 6), (4, 8)]
            )
            self.assertEqual(r["thb_splits"], [[1, 2, 2]] * 4)
            self.assertLess(r["relative_residual"], 1e-8)
            self.assertAlmostEqual(
                r["volume_mm3"] / np.prod(case[3]), 1 - case[4] / 3, places=10
            )
            energies.append(r["strain_energy_n_mm"] / np.prod(case[3]))
        np.testing.assert_allclose(*energies, rtol=1e-8, atol=0)
        limited = run(case, 4, "predict", cap=history(r)[0]["free_dofs"] - 1)
        self.assertFalse(limited["thb_adaptivity"]["predicted"])
        self.assertEqual(history(limited)[0]["depth"], 2)
        self.assertEqual(limited["thb_adaptivity"]["stop"], "dof_budget")
