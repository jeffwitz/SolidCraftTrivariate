"""Oracle checks and bulk-mass counterexamples for the quadrature claim."""

import unittest
import numpy as np

import control
import replay
import panels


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


class PanelChecks(unittest.TestCase):
    def test_composite_is_not_order_24(self):
        x, w = panels.composite(1, 6)
        self.assertEqual(len(x), 24)
        for k in range(4):
            t = 4 * x[6 * k : 6 * (k + 1)] - k
            a = 4 * w[6 * k : 6 * (k + 1)]
            self.assertTrue(np.all((t > 0) & (t < 1)))
            for degree in range(12):
                self.assertAlmostEqual(a @ t**degree, 1 / (degree + 1), places=13)
        with self.assertRaises(ValueError):
            panels.composite(1, 10)

    def test_band_contains_switches_with_moving_cutoff_and_ties(self):
        # The largest entry goes above half, so one fewer leaf is needed.
        first, second = trial([4, 3, 3]), trial([7, 2, 1])
        hit, data = panels.band(first, second)
        self.assertEqual(data["leaves"], 3)
        np.testing.assert_array_equal(hit, [True, True, True])
        rng = np.random.default_rng(42)
        for _ in range(50):
            p, f = (trial(rng.integers(1, 12, size=47)) for _ in range(2))
            band, _ = panels.band(p, f)
            changes = set(p["marks"]) ^ set(f["marks"])
            self.assertTrue(changes.issubset(set(np.flatnonzero(band))))
            np.testing.assert_array_equal(band, panels.band(f, p)[0])

    def test_retention_checks_both_sizes(self):
        stats = panels.membership(np.arange(9), np.arange(10))
        self.assertTrue(stats["passes"])
        self.assertAlmostEqual(stats["jaccard_distance"], 0.1)
        self.assertEqual(stats["entries"], 1)
        self.assertFalse(panels.membership(np.arange(11), np.arange(9))["passes"])


if __name__ == "__main__":
    unittest.main()
