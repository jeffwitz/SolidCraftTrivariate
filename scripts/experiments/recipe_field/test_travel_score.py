"""Independent checks of component selection and gates, no fitted C5 solve."""

import unittest
from imposed import adapted, prescribed, plane_fit
from space import Space
from test_field import pair
from travel import select
from travel_audit import trace_rank
from travel_score import field_checks, scale_to_pressure


class LocalPatch(unittest.TestCase):
    def test_mask_and_rank(self):
        for curved in [False, True]:
            raw = pair(curved)
            patch = list(select(raw, True))
            self.assertEqual(patch, [(0, (2, 1))])
            for levels in ([0, 1], [2, 1]):
                s = Space(adapted(raw, patch), levels)
                u, mask = prescribed(s, patch, {0: 3.0, 2: -2.0})
                rank = trace_rank(s, patch)
                self.assertEqual(mask.sum(), 2 * rank["columns"])
                self.assertFalse(mask[:, 1].any())
                self.assertTrue((mask[:, 2] == mask[:, 0]).all())
                self.assertTrue((u[mask[:, 2]] == [3.0, 0.0, -2.0]).all())
                self.assertFalse(mask[: len(raw.x)][raw.x[:, 0] > 1.0].any())
                self.assertGreater(rank["min_gram"], 0.0)

    def test_refusals(self):
        raw = pair(False)
        top = list(select(raw, True))
        v, neighbour = raw.corners[0, 0, :, 1]
        with self.assertRaisesRegex(ValueError, "rank"):
            plane_fit(raw, v, {neighbour})
        s = Space(adapted(raw, top), [1, 0])
        for values in [{}, {-1: 0.0}, {0: float("nan")}]:
            with self.assertRaises(ValueError):
                prescribed(s, top, values)
        raw.fixed.add(v)
        with self.assertRaisesRegex(ValueError, "conflict"):
            adapted(raw, top)

    def test_reaction_not_pressure(self):
        d = -2.0
        trial = dict(
            target_mm=d,
            imposed=1,
            force=[0.0, 0.0, 0.0],
            reaction=[0.0, 0.0, -6.0],
            energy=6.0,
            area=4.0,
            work_error=0.0,
            imbalance=0.0,
            residual=0.0,
            affine_max=0.0,
            free=10,
            peak_KiB=300,
            trace={
                "selected": dict(
                    area=2.0, mean=d, max_about_d=0.0, rms_about_d=0.0, tangent_max=1.0
                ),
                "outside": dict(area=2.0, max_about_d=1.0, stdev=0.5),
            },
        )
        self.assertTrue(all(field_checks("local", trial, d).values()))
        trial["force"][2] = -4.0
        self.assertFalse(field_checks("local", trial, d)["no_pressure"])
        trial["trace"]["outside"]["stdev"] = 0.0
        self.assertFalse(field_checks("local", trial, d)["local_only"])
        modified = scale_to_pressure(trial, {"energy": 2.0, "area": 4.0})
        self.assertEqual(modified["mean_mm"], -1.0)
        self.assertEqual(modified["reaction_N"], -3.0)
        self.assertEqual(modified["energy_Nmm"], 1.5)
