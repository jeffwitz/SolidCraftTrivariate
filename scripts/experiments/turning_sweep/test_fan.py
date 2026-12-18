"""Independent polynomial checks and transactional negative controls."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import random
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from determinant import zeros, profile_error, restriction
from replay import run
from fan import section, solve


def box(matrix, shift=0):
    # The exact test map x=u²+u*v², y=-v, z=w has det=2u+v².
    return [
        (shift + matrix[i][k], -F(k, 3), F(j, 3), F(1))
        for i, j, k in product(range(4), repeat=3)
    ]


class EndTests(unittest.TestCase):
    def test_strata(self):
        data = [
            [F(i * (i - 1), 6) + F(i * k * (k - 1), 18) for k in range(4)]
            for i in range(4)
        ]
        rng = random.Random(5824)
        for _ in range(50):
            scale = F(rng.randrange(1, 100), rng.randrange(1, 100))
            rows = box(data, rng.randint(-50, 50))
            net = [(scale * y, scale * z, scale * x, w) for x, y, z, w in rows]
            self.assertEqual(
                zeros(net), {(-1, h, -1): ((0, 0, 2), (1, 0, 0)) for h in [-1, 0, 1]}
            )

    def test_inversion_and_wrong_zero(self):
        normal = box([[F(i, 3)] * 4 for i in range(4)])
        self.assertEqual(zeros(normal), {})
        with self.assertRaises(ValueError):
            zeros([(-x, y, z, w) for x, y, z, w in normal])
        self.assertIn(
            (-1, 0, 0), zeros(box([[F(i * (i - 1), 6)] * 4 for i in range(4)]))
        )

    def test_mismatched_handle(self):
        old = [(F(i), F(i * i)) for i in range(4)]
        q = restriction(old, F(1, 4), False)
        with self.assertRaises(ValueError):
            profile_error(old, q, F(1, 4))
        q[1] = q[0]
        self.assertEqual(profile_error(old, q, F(1, 4)), F(3, 64))

    def test_no_opening(self):
        with self.assertRaises(ValueError):
            section(
                [
                    (0, 2, 0, 0, F(1, 2)),
                    (1, 3, 0, 0, F(1, 2)),
                    (0, 1, 2, 1, F(1, 2)),
                    (2, 3, 2, 1, F(1, 2)),
                ]
            )

    def test_inconsistent_rows_do_not_modify_controls(self):
        pts = {0: (0, 0, 0, 1)}
        before = pts.copy()
        with self.assertRaises(ValueError):
            solve([({0: F(1)}, (0, 0, 0, 1)), ({0: F(1)}, (0, 0, 1, 1))], pts)
        self.assertEqual(pts, before)

    def test_refused_candidate_not_published(self):
        with TemporaryDirectory() as d:
            source, out = Path(d) / "before", Path(d) / "after"
            source.write_bytes(b"original")
            with (
                patch("replay.emit", side_effect=lambda s, p, h: p.write_bytes(b"bad")),
                patch("replay.check", side_effect=ValueError),
            ):
                with self.assertRaises(ValueError):
                    run(source, out)
            self.assertEqual(list(Path(d).iterdir()), [source])
            self.assertEqual(source.read_bytes(), b"original")


if __name__ == "__main__":
    unittest.main()
