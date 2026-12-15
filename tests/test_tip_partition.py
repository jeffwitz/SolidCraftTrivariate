"""Independent trapezoid oracle for the local cap around a monotone tip."""

import unittest
from pathlib import Path
import random
import sys
import sympy as sp

root = Path(__file__).resolve().parents[1] / "scripts/experiments"
sys.path[:0] = [str(root), str(root / "compact_pocket")]
from tip_partition import partition, control_net, r, t


class Tip(unittest.TestCase):
    def test_seeded(self):
        rng = random.Random(93893)
        for i in range(50):
            x, y, z = [rng.randint(-100, 100) for _ in range(3)]
            h = rng.randint(1, 20)
            w = rng.randint(1, h)
            depth = rng.randint(1, 10)

            def line(sign):
                return [(x + k * w, y + sign * (3 - k) * h) for k in range(4)]

            pieces, vol = partition(line(-1), line(1), z, z + depth)
            self.assertEqual(vol, (3 * (w + h) * 12 * h - 9 * w * h) * depth)
            for xy, q, _ in pieces:
                self.assertGreater(q, 0)
                net = control_net(xy, z, z + depth)
                # Compare the four-control representation at a non-nodal point.
                v = sp.Rational(1, 3)
                for j in (0, 1):
                    pt = (
                        sum((a * net[k, j, 0, :2] for k, a in enumerate((8, 12, 6, 1))))
                        / 27
                    )
                    self.assertEqual(list(pt), list(xy.subs({t: v, r: j})))
            for a, b in [(0, 1), (3, 2)]:
                self.assertEqual(pieces[a][0].subs(t, 0), pieces[b][0].subs(t, 1))
            self.assertEqual(pieces[1][0].subs(t, 0), pieces[3][0].subs(t, 1))

    def test_refusals(self):
        a = [(0, 0), (1, 1), (2, 2), (3, 3)]
        b = [(0, 6), (1, 5), (2, 4), (3, 3)]
        for bad in [a[:-1], a[:1] + [(1, 4)] + a[2:], a[:-1] + [(3, 4)]]:
            with self.assertRaises(ValueError):
                partition(bad, b, 0, 1)
        with self.assertRaises(ValueError):
            partition(a, b, 1, 1)

    def test_sweep_frames(self):
        from tip_partition import walls

        for axis in range(3):
            parents = []
            for sign in (-1, 1):
                net = []
                for i in range(4):
                    for j in range(2):
                        for z in range(2):
                            v = [i, sign * (3 - i + j), z]
                            net.append(v[axis:] + v[:axis] + [1])
                parents.append(
                    dict(id=sign, controls=net, degrees=[3, 1, 1], shape=[4, 2, 2])
                )
            found = list(walls(dict(parents=parents)))
            self.assertEqual(len(found), 1)
            self.assertEqual(found[0][-1][0], (-axis) % 3)
