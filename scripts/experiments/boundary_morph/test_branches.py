"""Independent ancestry, veto, and regular-band checks."""

import unittest
import numpy as np
from fixtures import plate, oval, exterior, wall
from morph import build
from branches import Branches, intervals
from medial import metric_groups
from test_morph import transform, contains
from types import SimpleNamespace


class BranchTests(unittest.TestCase):
    def verify(self, b):
        markers = [p.mean(0) for p in b.guide.rims[1:]]
        for band in b.bands:
            vals = np.linspace(band.low, band.high, 5)
            grid = b.connect(band.holes, band.holes[::-1], vals, 160)
            want = np.isin(np.arange(1, len(markers) + 1), band.holes)
            np.testing.assert_array_equal(
                contains(grid, markers), np.tile(want, (len(vals), 1))
            )
        for band in b.reserved:
            with self.assertRaisesRegex(ValueError, "regular band"):
                b.connect(band.holes, band.holes, [band.low, band.high], 48)

    def test_compatible_intermediate(self):
        loops = [oval(0, 0, 20, 12), *(oval(x, 0, 2, 2, 48) for x in (-10, -4, 10))]
        for p, k in [(loops, 1), ([transform(q) for q in loops], 2)]:
            b = Branches(build(p, 0.3 * k, 0.7 * k))
            self.assertFalse(b.reserved)
            self.assertIn((1, 2), [band.holes for band in b.bands])
            self.verify(b)

    def test_conflict(self):
        for pitch in (0.4, 0.7):
            for loops, k in [(plate(), 1), ([transform(p) for p in plate()], 2)]:
                b = Branches(build(loops, 0.8 * k, pitch * k))
                self.assertEqual([x.holes for x in b.reserved], [(1, 2)])
                self.assertIn((2, 3), metric_groups(3, b.contacts))
                self.assertEqual(
                    {x.holes for x in b.bands}, {(1,), (2,), (3,), (1, 2, 3)}
                )
                self.verify(b)
                with self.assertRaisesRegex(ValueError, "different ancestry"):
                    b.connect((1, 2), (2, 3), [0.01, 0.02], 40)
                # The third opening survives the unrelated first merger.
                first = b.transitions[0]
                b.connect((3,), (3,), [first.low, first.high], 64)
                with self.assertRaisesRegex(ValueError, "regular band"):
                    b.connect((1,), (1,), [first.low, first.high], 64)

    def test_tied_events_are_not_serialized_into_fake_bands(self):
        g = SimpleNamespace(
            rims=[None] * 4, merges=[(0.3, 7, [1], [2]), (0.3, 7, [1, 2], [3])]
        )
        bands, joints = intervals(g, 0.2)
        self.assertEqual(len(bands), 4)
        self.assertEqual(len(joints), 1)
        self.assertEqual(joints[0].output, (1, 2, 3))
        self.assertEqual(len(joints[0].inputs), 3)

    def test_real_section(self):
        loops = [exterior(), wall()]
        for p, k in [(loops, 1), ([transform(q) for q in loops], 2)]:
            b = Branches(build(p, 0.8 * k, 0.7 * k))
            self.assertEqual(len(b.bands), 1)
            self.assertFalse(b.transitions)
            self.verify(b)

    def test_seeded_families(self):
        rng = np.random.default_rng(815)
        for case in range(50):
            n = case % 4 + 1
            loops = [oval(0, 0, 19, 10, 64)]
            for x in (np.arange(n) - (n - 1) / 2) * 7:
                loops.append(oval(x, rng.uniform(-1, 1), *rng.uniform(1, 2, 2), n=20))
            for p, k in [(loops, 1), ([transform(q) for q in loops], 2)]:
                b = Branches(build(p, 0.2 * k, 1.3 * k))
                self.assertEqual(len(b.guide.merges), n - 1)
                self.verify(b)


if __name__ == "__main__":
    unittest.main()
