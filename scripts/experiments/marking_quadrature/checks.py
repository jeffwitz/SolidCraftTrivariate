"""Oracle checks and bulk-mass counterexamples for the quadrature claim."""

import unittest
import numpy as np

import control
import replay


def trial(values):
    eta = np.array(values)
    ids = replay.indicator.bulk_mark(eta)
    rows = np.arange(100)
    return dict(eta=eta, marks=ids, split=ids, active=rows, strong=rows, free=300)


class MarkingChecks(unittest.TestCase):
    def test_control(self):
        control.check()

    def test_rational_parameter(self):
        # x = 2t / (1 + t), y and z unchanged. Exact domain is the unit cube.
        xyz = np.indices((3, 3, 3)).reshape(3, -1).T / 2
        w = 1 + xyz[:, 0]
        xyz[:, 0] *= 2 / w
        frame = dict(
            n=np.ones(3, int), axes=np.eye(3), h=np.ones(3), origin=np.zeros(3)
        )
        layout = dict(
            rows=[np.zeros((1, 3), int)], scales=np.ones((1, 3), int), offsets=[0, 1]
        )
        chart = dict(field_degrees=[2] * 3, field_xyz=xyz, field_weights=w)
        m, count = control.integrate(
            [chart], frame, layout, [[np.linspace(0, 1, 9)] * 3]
        )
        exact = 1 / np.prod(np.indices((5, 5, 5)).reshape(3, -1) + 1, axis=0)
        self.assertEqual(count, 512000)
        np.testing.assert_allclose(m[0][0], exact, rtol=1e-12, atol=1e-12)

    def test_tied_mass_allows_different_cells(self):
        a, b = trial([50, 50]), trial([49.9, 50.1])
        check = replay.comparison(a, b, controls=False)
        self.assertTrue(check["passes"])
        self.assertEqual(check["symmetric_difference"]["marks"], 2)
        self.assertAlmostEqual(check["trial_on_control"]["regret"], 0.002)
        self.assertAlmostEqual(check["control_on_trial"]["regret"], 0.0)

    def test_equal_totals_can_hide_a_missed_feature(self):
        a, b = trial([51, 49]), trial([2, 98])
        check = replay.comparison(a, b, controls=False)
        self.assertFalse(check["passes"])
        self.assertAlmostEqual(check["trial_on_control"]["regret"], 0.96)

    def test_support_or_expansion_flag_is_separate(self):
        a, b = trial([80, 20]), trial([80, 20])
        a["strong"] = a["strong"][1:]
        check = replay.comparison(a, b, controls=True)
        self.assertTrue(check["passes"])
        self.assertTrue(check["flagged"])
        b["strong"] = a["strong"]
        a["split"] = np.array([0, 1])
        self.assertTrue(replay.comparison(a, b, controls=True)["flagged"])


if __name__ == "__main__":
    unittest.main()
