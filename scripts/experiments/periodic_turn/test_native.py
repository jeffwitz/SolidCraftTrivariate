"""Local lift regressions, without archived FEM data."""

import unittest
from native_turn import u, r, w, R, QQ, lift, audit


class LiftTest(unittest.TestCase):
    def test_shear(self):
        left = (u - 1, u - 1)
        right = (u**2, 2 * u + u**2)
        patch = ([left, right], 1, QQ(2), QQ(0), QQ(1))
        self.assertFalse(audit(patch)["aligned"])
        f = (1 - r) ** 3
        traces = []
        raw = []
        for e, arc in enumerate((right, left)):
            x, z = arc
            t = u if not e else 1 - u
            p = lift(arc, e, QQ(2), f, R.zero)
            naive = (1 + 2 * t) * (1 - t) ** 2 * f * w**2 * (1 - w) ** 2

            def dz(q):
                return (q.diff(u) - x.diff(u) * q.diff(r) / 2).compose(u, e) / z.diff(
                    u
                ).compose(u, e).get((0, 0, 0))

            traces.append(dz(p))
            raw.append(dz(naive))
        self.assertEqual(traces, [R.zero, R.zero])
        self.assertNotEqual(*raw)

    def test_refuse_gap_and_leak(self):
        with self.assertRaisesRegex(ValueError, "gap"):
            audit(([(u, u), (1 + u, 2 + u)], 1, QQ(1), QQ(0), QQ(1)))
        with self.assertRaisesRegex(ValueError, "leaking"):
            lift((u, u), 0, QQ(1), (1 - r) ** 2, R.zero)


if __name__ == "__main__":
    unittest.main()
