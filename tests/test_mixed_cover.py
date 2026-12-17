"""Independent moving cuts of a solid box and counterexamples."""

from copy import deepcopy
from fractions import Fraction as Q
import random
import unittest
import numpy as np
from mixed_cover import compact
from mixed_physical import grids, integrate
from mixed_sections import level


def constant(v):
    return [Q(v)] * 4


def model(rows, scale=1, shift=(0, 0, 0), turn=0):
    return dict(
        sections=[np.array(p, object) for p in rows],
        caps=[],
        volume=scale**3,
        origin=np.array(shift),
        axes=np.roll(np.eye(3), turn, axis=0),
    )


X = [Q(i, 3) for i in range(4)]
A = constant(0)
B = constant(1)


def family(seed, count):
    gen = random.Random(seed)
    for i in range(count):
        s = gen.randint(1, 14)
        shift = [gen.randint(-55, 55) for _ in range(3)]
        # A non-slicing tiling with a curved inner cross and four T joins.
        b, c, e, f = [
            [Q(k + gen.randrange(1, 12), 48) for _ in range(4)] for k in (0, 32, 0, 32)
        ]
        cuts = [(A, b, A, f), (A, c, f, B), (b, B, A, e), (c, B, e, B), (b, c, e, f)]
        if i % 2:
            cuts = [(z, Z, y, Y) for y, Y, z, Z in cuts]
        gen.shuffle(cuts)
        yield model(
            [
                [
                    [(x + d) * s for x in line]
                    for d, line in zip(
                        [shift[0], shift[1], shift[1], shift[2], shift[2]], (X, *row)
                    )
                ]
                for row in cuts
            ],
            s,
            shift,
            i % 3,
        )


def verify(m):
    before = deepcopy(m)
    result = compact(m)
    assert len(result["sections"]) == 1
    assert len(m["sections"]) == len(before["sections"])
    np.testing.assert_array_equal(m["sections"], before["sections"])
    powers = np.indices((5, 5, 5)) + 1
    expected = 1 / powers.prod(0).ravel()
    worst = 0.0
    g = grids(m, 4, True)
    for cancel, shortcut in [(False, True), (True, True), (True, False)]:
        M, F, stats = integrate(m, g, shortcut, cancel=cancel)
        if cancel and shortcut:
            assert stats["certified_full"] == stats["leaves"]
        for rows, mask in zip(M, g[1]):
            error = abs(rows * mask.size / m["volume"] - expected)
            worst = max(worst, error.max())
        assert abs(stats["area_mm2"] / m["volume"] ** (2 / 3) - 1) < 1e-10
    assert worst < 1e-10
    return worst


class SectionCover(unittest.TestCase):
    def test_partial_joins(self):
        for i, m in enumerate(family(0x4AC14A2C, 50)):
            with self.subTest(case=i):
                verify(m)

    def test_inclined_wall(self):
        b = [Q(1, 4) + x / 2 for x in X]
        m = model([(X, A, b, A, B), (X, b, B, A, B)])
        n = np.array([1, 3, 1])
        ids = np.array([[0, 1, 0]])
        expected = 1 / (3 * (np.indices((5, 5, 5)) + 1).prod(0))
        for test in (None, compact(m)):
            V, _, stations, full = level(m, n, ids, cover=test)
            self.assertEqual(full, int(test is not None))
            self.assertEqual(stations, 23 * (6 if test is None else 1))
            np.testing.assert_allclose(V.reshape(5, 5, 5), expected, rtol=1e-12)

    def test_real_slot_and_region_mismatch(self):
        b = constant(Q(1, 2))
        m = model([(X, A, b, A, B), (X, b, B, A, B)])
        m["sections_tags"] = ["left", "right"]
        self.assertEqual(len(compact(m)["sections"]), 2)
        del m["sections_tags"]
        m["sections"][1][1] += Q(1, 10**18)
        self.assertEqual(len(compact(m)["sections"]), 2)
        m["sections"][1][1] = np.array(b) + Q(1, 1000)
        m["volume"] = 0.999
        v, _, stats = integrate(m, grids(m, 3, False), cancel=True)
        self.assertAlmostEqual(stats["volume_mm3"], 0.999)
        self.assertEqual(stats["certified_full"], 18)
        self.assertTrue(np.all(v[0].reshape(3, 3, 3, 125)[:, 1, :, 0] < 1 / 27))

    def test_unmatched_t_and_tangent(self):
        b = constant(Q(1, 2))
        m = model([(X, A, b, A, B), (X, b, B, A, b)])
        self.assertEqual(len(compact(m)["sections"]), 2)
        m["volume"] = 0.75
        _, _, stats = integrate(m, grids(m, 4, False), cancel=True)
        self.assertAlmostEqual(stats["area_mm2"], 0.5)
        # Match at both end stations only.
        m = model([(X, A, b, A, B), (X, [b[0], Q(2, 3), Q(2, 3), b[-1]], B, A, B)])
        self.assertEqual(len(compact(m)["sections"]), 2)
        m["sections"][0][2, 1] = 0.5
        with self.assertRaises(ValueError):
            compact(m)

    def test_caps(self):
        m = model([(X, A, B, A, B)])
        m["caps"] = [
            np.array(row, object)
            for row in [[1, 2, 0, 1, 0, 1, 0, 1, 0, 1], [1, 2, 1, 3, 1, 2, 0, 1, 0, 1]]
        ]
        (cap,) = compact(m)["caps"]
        np.testing.assert_array_equal(cap, [1, 2, 0, 3, 0, 2, 0, 1, 0, 1])
        m["caps"][1][4] = Q(3, 2)
        self.assertEqual(len(compact(m)["caps"]), 2)
