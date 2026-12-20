"""Post-freeze sensitivity checks on copies of the J2b archive, never tuning."""

from fractions import Fraction as Q
import json
import unittest

import numpy as np

from pocket import OUT, topology


def cells(name):
    out = {}
    for row in map(json.loads, (OUT / f"{name}.jsonl").read_text().splitlines()):
        net = np.array([[Q(v) for v in h] for h in row["controls"]], dtype=object)
        out[tuple(row["cell"])] = net.reshape(*(d + 1 for d in row["degree"]), 4)
    return out


class Vetoes(unittest.TestCase):
    def test_seam_and_missing_column(self):
        if not __debug__:
            self.fail("Assertions required")
        for name in ("circle", "spline"):
            with self.subTest(case=name):
                nets = cells(name)
                original = topology(nets, 2)
                core = nets[3, 0, 1]
                x = core[-1, 1, 1, 0]
                core[-1, 1, 1, 0] += Q(1, 10**15)
                with self.assertRaises(AssertionError):
                    topology(nets, 2)
                core[-1, 1, 1, 0] = x
                missing = nets.pop((2, 0, 1))
                with self.assertRaises(AssertionError):
                    topology(nets, 2)
                nets[2, 0, 1] = missing
                restored = topology(nets, 2)
                self.assertEqual(original["interior_faces"], restored["interior_faces"])
                self.assertEqual(original["exterior_faces"], restored["exterior_faces"])
                self.assertCountEqual(
                    original["extraordinary"], restored["extraordinary"]
                )


if __name__ == "__main__":
    unittest.main()
