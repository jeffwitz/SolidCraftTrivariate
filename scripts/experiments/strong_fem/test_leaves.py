"""Small independent checks on the offline closure and marking rules."""

from fractions import Fraction as F
import random
import unittest
import numpy as np

from leaf_closure import close, pinwheel
from leaf_corners import layout
from leaf_geometry import UNIT, check_cover, check_final, nets, patch, split_directions
from trace import Plane


class LocalChecks(unittest.TestCase):
    def setUp(self):
        self.tile = dict(
            id="unit", d=[1, 1, 1], net=[[0, 0, 1], [0, 2, 1], [2, 0, 1], [2, 2, 1]]
        )

    def test_collinear_extension(self):
        self.assertEqual(
            split_directions(self.tile, np.array([[-10, 0, 1]]), 0.5), (False, False)
        )
        self.assertEqual(
            split_directions(self.tile, np.array([[1, 0, 1]]), 0.5), (True, True)
        )

    def test_exact_restriction(self):
        s = patch(self.tile, (F(1, 7), F(2, 5)), (F(1, 11), F(9, 10)))
        self.assertEqual(s["net"][2], [F(4, 5), F(2, 11), 1])

    def test_invalid_span_and_map(self):
        for tile in [
            dict(self.tile, d=[2, 1, 1]),
            dict(
                self.tile,
                net=list(reversed(self.tile["net"][:2])) + self.tile["net"][2:],
            ),
        ]:
            with self.assertRaises(ValueError):
                patch(tile, UNIT, UNIT)

    def test_gap_cannot_cancel_overlap(self):
        with self.assertRaises(ValueError):
            check_cover([(0, UNIT, (0, F(1, 2))), (0, UNIT, (F(1, 4), F(3, 4)))], 1)

    def test_crossed_corner_and_cap(self):
        tiles, leaves = layout(random.Random(2), True)
        before = list(leaves)
        with self.assertRaises(ValueError):
            close(tiles, leaves, "bounded", len(leaves))
        self.assertEqual(leaves, before)
        with self.assertRaises(ValueError):
            check_final(Plane(nets(tiles, leaves), 1), Plane(tiles, 1))
        final, n = close(tiles, leaves, "hybrid")
        self.assertLessEqual(n, 2)
        check_cover(final, len(tiles))
        check_final(Plane(nets(tiles, final), 1), Plane(tiles, 1))

    def test_four_sides(self):
        cuts = [{F(1, 7), F(9, 10)}, {F(1, 11)}, {F(2, 3)}, {F(1, 4), F(3, 5)}]
        leaves = list(pinwheel((0, UNIT, UNIT), cuts))
        self.assertEqual(len(leaves), 4 * 4 + 10)
        check_cover(leaves, 1)
        check_final(Plane(nets([self.tile], leaves), 1), Plane([self.tile], 1))


if __name__ == "__main__":
    unittest.main()
