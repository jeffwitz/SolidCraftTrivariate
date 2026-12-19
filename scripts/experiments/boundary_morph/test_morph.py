"""Engineering checks of optional guides; no mechanical benchmark."""

import unittest
import numpy as np
from matplotlib.path import Path
from fixtures import oval, plate, wall, exterior, native_rims
from morph import build
from radial import Morph, RationalRim
from section_mesh import roll


ROT = np.array([[0.0, -1.0], [1.0, 0.0]])
SHIFT = np.array([54.0, 27.0])


def transform(p):
    return 2 * p @ ROT + SHIFT


def moved_rim(rim):
    return RationalRim(
        [np.c_[2 * p[:, :2] @ ROT + SHIFT * p[:, 2:], p[:, 2]] for p in rim.arcs]
    )


def contains(rings, points):
    return np.array([Path(ring).contains_points(points) for ring in rings], int)


def samples(rim):
    # Direct de Casteljau-independent Bernstein readback of source controls.
    from scipy.special import comb

    out = []
    for c in rim.arcs:
        t = np.arange(13)[:, None] / 13
        k = np.arange(len(c))
        n = len(c) - 1
        h = (comb(n, k) * t**k * (1 - t) ** (n - k)) @ c
        out.extend(h[:, :2] / h[:, 2:])
    return np.array(out)


class MorphTests(unittest.TestCase):
    def check_topology(self, g):
        marks = [0] + [v for v, *_ in g.merges] + [1]
        seeds = [p.mean(0) for p in g.rims[1:]]
        for k, (a, b) in enumerate(zip(marks, marks[1:])):
            if a == b:
                continue
            rings = g.level((a + b) / 2)
            self.assertEqual(len(rings), len(seeds) - k)
            mat = contains(rings, seeds)
            self.assertTrue((mat.sum(0) == 1).all() and (mat.sum(1) > 0).all())
        for v, *_ in g.merges:
            with self.assertRaises(ValueError):
                g.level(v)

    def test_seeded_loops(self):
        rng = np.random.default_rng(952)
        for case in range(50):
            count = case % 4 + 1
            x = np.arange(count) * 7 - (count - 1) * 3.5
            loops = [oval(0, 0, 18, 10, 96)]
            for i in x:
                loops.append(oval(i, rng.uniform(-1, 1), *rng.uniform(1, 2, 2), n=24))
            for shape, k in [(loops, 1), ([transform(p)[::-1] for p in loops], 2)]:
                g = build(shape, 0.23 * k, 1.14 * k)
                self.assertEqual(len(g.merges), count - 1)
                self.check_topology(g)

    def test_annulus(self):
        rings = [oval(0, 0, 10, 10, 128), oval(0, 0, 3, 3, 128)]
        for loops, k, center in [
            (rings, 1, np.zeros(2)),
            ([transform(p) for p in rings], 2, SHIFT),
        ]:
            g = build(loops, k * 0.5, k * 0.45)
            r = np.linalg.norm(g.points - center, axis=1) / k
            ref = np.log(r / 3.5) / np.log(9.5 / 3.5)
            np.testing.assert_allclose(g.phi, ref, rtol=0, atol=0.02)
            self.check_topology(g)

    def test_concavity(self):
        for pitch in (0.4, 0.7):
            for p, k in [(plate(), 1), ([transform(p) for p in plate()], 2)]:
                g = build(p, 0.8 * k, k * pitch)
                self.check_topology(g)
                self.assertEqual(len(g.merges), 2)
                with self.assertRaisesRegex(ValueError, "mergers"):
                    Morph(g, *native_rims())

    def test_crossing(self):
        loops = [exterior(), wall()]
        rims = native_rims()
        for p, k, ends in [
            (loops, 1, rims),
            ([transform(p) for p in loops], 2, list(map(moved_rim, rims))),
        ]:
            g = build(p, 0.8 * k, 0.7 * k)
            self.check_topology(g)
            chart = Morph(g, *ends)
            for v, rim in enumerate(ends):
                xy = samples(rim)
                r = xy - chart.center
                angle = np.arctan2(r[:, 1], r[:, 0])
                mapped = chart.grid(angle, np.array([v]))[0]
                np.testing.assert_allclose(mapped, xy, atol=1e-10, rtol=0)
            angle = np.arange(2048) * 2 * np.pi / 2048
            xy = chart.grid(angle, np.linspace(0, 1, 65))
            radii = np.linalg.norm(xy - chart.center, axis=2)
            self.assertTrue((np.diff(radii, axis=0) > 0).all())
            for rim, collar in zip(g.rims, g.collars):
                e = roll(rim) - rim
                n = np.c_[-e[:, 1], e[:, 0]] / np.linalg.norm(e, axis=1)[:, None]
                np.testing.assert_allclose(
                    ((collar - rim) * n).sum(1), k * 0.8, atol=1e-10
                )

    def test_refusals(self):
        outer = oval(0, 0, 10, 10)
        hole = oval(0, 0, 2, 2)
        for loops, depth in [
            ([outer], 1),
            ([outer, hole], -1),
            ([outer, hole], 5),
            ([outer, hole, hole.copy()], 1),
            ([outer, hole, hole / 2], 0.1),
            ([outer, hole + [9, 0]], 0.5),
            ([outer, hole + [7, 0]], 0.7),
            ([outer, hole[[0, 42, 1, 69]]], 0.5),
        ]:
            before = [p.tobytes() for p in loops]
            with self.assertRaises(ValueError):
                build(loops, depth, 0.7)
            self.assertEqual(before, [p.tobytes() for p in loops])


if __name__ == "__main__":
    unittest.main()
