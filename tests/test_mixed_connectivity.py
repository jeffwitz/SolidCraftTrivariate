"""Cartesian oracle for the positive set of a truncated spline on a fork."""

from fractions import Fraction as Q
import random
import unittest
import numpy as np
from mixed_connectivity import audit, components, duplicate
from mixed_physical import grids
from physical_hierarchy import transform
from test_mixed_cover import X, A, B, constant, family, model


def fork(a, b, h, scale=1, shift=(0, 0, 0), turn=0):
    L, R, C = map(constant, (a, b, h))
    rows = [(X, A, B, A, C), (X, A, L, C, B), (X, R, B, C, B)]
    m = model(
        [
            [
                [(v + d) * scale for v in rail]
                for rail, d in zip(
                    box, (shift[0], shift[1], shift[1], shift[2], shift[2])
                )
            ]
            for box in rows
        ],
        scale,
        shift,
        turn,
    )
    m["volume"] = float((1 - (b - a) * (1 - h)) * scale**3)
    return m


def check_forks(seed, count):
    rng = random.Random(seed)
    for i in range(count):
        n = rng.randrange(3, 8)
        a = Q(rng.randrange(4, 10), 20)
        b = a + Q(rng.randrange(1, 6), 20)
        h = Q(rng.randrange(2, 12), 20)
        m = fork(
            a, b, h, rng.randint(1, 13), [rng.randint(-50, 50) for _ in range(3)], i % 3
        )
        grid = grids(m, n, False)
        sites = transform(*grid)[1]
        leaves, g = components(m, grid)
        # A quadratic cardinal column spans (j-2,j+1) in cell units.
        # It reaches both arms but none of the base iff the three
        # inequalities below hold, including a lower end at the notch.
        ids = (sites + 0.5).astype(int)
        expected = {
            j
            for j, (_, y, z) in enumerate(ids.tolist())
            if y - 2 < n * a and y + 1 > n * b and z - 2 >= n * h
        }
        got = {j for j, p in enumerate(g) if len(p) > 1}
        assert all(len(p) <= 2 for p in g)
        assert expected == got, (i, n, a, b, h, expected ^ got)
        assert len(leaves) >= len(set(leaves))
        src, _, ops = duplicate(grid, leaves, g)
        assert len(src) == sum(map(bool, g)) + len(expected)
        for op, _ in ops:
            np.testing.assert_array_equal(np.asarray(op.sum(1)).ravel(), 1.0)


class Connectivity(unittest.TestCase):
    def test_uniform(self):
        check_forks(0x3FCA279E, 50)

    def test_shuffled_tiling(self):
        for m in family(0x4AC14A2C, 5):
            for local in (True, False):
                a = audit(m, grids(m, 4, local))
                self.assertEqual(a["split_columns"], 0)
                self.assertEqual(a["multiple_fragment_leaves"], 0)

    def test_narrow_slot_and_bridge(self):
        m = fork(Q(1, 2), Q(1, 2) + Q(1, 10**18), Q(1, 4))
        for local in (False, True):
            g = grids(m, 5, local)
            a = audit(m, g)
            self.assertGreater(a["split_columns"], 0)
            self.assertGreater(a["multiple_fragment_leaves"], 0)
        # An extremely thin bridge across the arms near the open end
        # connects the basis functions touching that end only.
        L, R = constant(Q(1, 2)), constant(Q(1, 2) + Q(1, 10**18))
        m["sections"].append(np.array([X, L, R, constant(1 - Q(1, 10**18)), B], object))
        grid = grids(m, 7, False)
        sites = transform(*grid)[1]
        _, groups = components(m, grid)
        self.assertTrue(all(len(p) < 2 for p, x in zip(groups, sites) if x[2] > 6))
        self.assertTrue(any(len(p) == 2 for p in groups))

    def test_point_contact_at_station(self):
        mid = constant(Q(1, 2))
        left = [v / 2 for v in X]
        right = [v + Q(1, 2) for v in left]
        # Their closures meet only at the centre, inside a single leaf.
        m = model([(left, A, mid, A, mid), (right, mid, B, mid, B)])
        for local in (False, True):
            grid = grids(m, 5, local)
            leaves, groups = components(m, grid)
            self.assertTrue(any(len(g) > 1 for g in groups))
            duplicate(grid, leaves, groups)
        m["sections"][0][0, 0] = 0.0
        with self.assertRaisesRegex(ValueError, "exact"):
            audit(m, grid)

    def test_edge_contact_and_refusals(self):
        mid = constant(Q(1, 2))
        m = model([(X, A, mid, A, mid), (X, mid, B, mid, B)])
        self.assertGreater(audit(m, grids(m, 3, False))["split_columns"], 0)
        m["caps"] = [np.array([1, 2, 0, 1, 0, 1, 0, 1, 0, 1], object)]
        with self.assertRaisesRegex(ValueError, "round"):
            audit(m, grids(m, 3, False))
        m = model(
            [
                (X, A, [Q(1, 2), Q(1, 6), Q(1, 6), Q(1, 2)], A, B),
                (X, constant(Q(3, 4)), B, A, B),
            ]
        )
        with self.assertRaisesRegex(ValueError, "tangential"):
            audit(m, grids(m, 4, False))
