"""Independent exact analytical patches; no frozen CAD inputs needed."""

from fractions import Fraction as F
from itertools import product
import random
import unittest
from kernel import interface, insert, apply, prolongation
from limit import compatible
from oracle import gradient


def patch(shift, scale, shear, axis):
    pts = {}
    cells = {}
    keys = {}
    for side in range(2):
        rows = []
        for i, j, k in product(range(4), repeat=3):
            idx = keys.setdefault((3 * side + i, j, k), len(keys))
            x = F(i, 3) if side else F(i, 3) - 1
            y = F(j, 3) + side * shear * x
            p = [scale * x, scale * y, scale * F(k, 3)]
            xyz = tuple(p[a] + t for a, t in zip(axis, shift))
            assert pts.setdefault(idx, (*xyz, F(1))) == (*xyz, 1)
            rows.append({idx: F(1)})
        cells[side] = rows
    return pts, cells


class Walls(unittest.TestCase):
    def test_sheared(self):
        rng = random.Random(9017)
        for _ in range(50):
            axis = [0, 1, 2]
            rng.shuffle(axis)
            pts, cells = patch(
                [rng.randint(-90, 90) for _ in axis],
                F(rng.randint(1, 10), rng.randint(1, 10)),
                F(rng.randint(1, 11), 9),
                axis,
            )
            eq = interface(cells, pts, (0, 1, 0), set())
            piv = {}
            for row in eq:
                insert(row, piv)
            # Equal transverse slopes on a bicubic trace impose 16 independent equations.
            self.assertEqual(len(piv), 16)
            lift = prolongation(piv)
            for row in eq:
                self.assertEqual(apply(row, lift), {})
            selected = {i: F(rng.randrange(-4, 5)) for i in pts.keys() - lift.keys()}
            values = {
                i: sum(v * selected[j] for j, v in r.items()) for i, r in lift.items()
            } | selected

            def jets(side):
                return gradient(cells[side], pts, values, 0, not side, False)

            self.assertEqual(jets(0), jets(1))
            # Corrupt an interior handle, leaving the full common trace intact.
            values[next(iter(cells[1][21]))] += 1
            self.assertEqual(jets(0)[0], jets(1)[0])
            self.assertNotEqual(jets(0)[1], jets(1)[1])
            self.assertTrue(
                any(sum(v * values[j] for j, v in eqn.items()) for eqn in eq)
            )

    def test_singular_limits(self):
        # x=u²+u*v², y=-v, z=w. The field u² is continuous, but
        # 2u/(2u+v²) has two different limits even though f_u(0,0)=0.
        pts = {}
        rows = []
        bad = {}
        good = {}
        for i, j, k in product(range(4), repeat=3):
            a = len(rows)
            rows.append({a: F(1)})
            pts[a] = (
                F(i * (i - 1), 6) + F(i * k * (k - 1), 18),
                -F(k, 3),
                F(j, 3),
                F(1),
            )
            bad[a] = F(i * (i - 1), 6)
            good[a] = F(j * (j - 1), 6)
        eq = list(compatible(rows, pts, (-1, 0, -1), ((1, 0, 0), (0, 0, 2))))
        self.assertTrue(any(sum(v * bad[j] for j, v in row.items()) for row in eq))
        self.assertFalse(any(sum(v * good[j] for j, v in row.items()) for row in eq))

    def test_bad_trace(self):
        pts, cells = patch([0] * 3, 1, 0, [0, 1, 2])
        cells[1][0] = cells[1][1]
        with self.assertRaises(AssertionError):
            interface(cells, pts, (0, 1, 0), set())

    def test_damaged_control_lift(self):
        import tempfile
        from pathlib import Path

        pts, cells = patch([0] * 3, 1, 0, [0, 1, 2])
        from oracle import check

        with tempfile.TemporaryDirectory() as out:
            file = Path(out) / "bad.csv"
            file.write_text("dependent,free,factor\n0,1,1\n")
            with self.assertRaises(AssertionError):
                check(file, pts, cells, {(0, 1, 0): 0}, set())


if __name__ == "__main__":
    unittest.main()
