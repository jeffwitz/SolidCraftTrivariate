"""Negative controls for the finite replay; no geometry build required."""

from fractions import Fraction as F
from pathlib import Path
import tempfile
import unittest

import verify


class JoinChecks(unittest.TestCase):
    def test_interior_column_on_every_axis(self):
        # One cubic in consecutive intervals, extruded in both other directions.
        for axis, stride in enumerate((16, 4, 1)):
            with self.subTest(axis=axis), tempfile.TemporaryDirectory() as output:
                path = Path(output) / "probe.data"
                path.write_text(f"A 0 1 {axis} 2 1/2\n")
                cells = {}
                for e in (0, 1):
                    cells[e] = []
                    for i in range(64):
                        t = F(i // stride % 4 + 3 * e, 6)
                        cells[e].append({0: 1 - t, 1: t})
                verify.verify_columns(path, cells, {})
                # Preserve unity and all corner rows. Break exactly one
                # interior coefficient in each successive derivative layer.
                for layer in (0, 1, 2):
                    index = 21 + (layer - 1) * stride
                    old = cells[1][index]
                    cells[1][index] = {0: F(1, 7), 1: F(6, 7)}
                    with self.assertRaises(AssertionError):
                        verify.verify_columns(path, cells, {})
                    cells[1][index] = old

    def test_side_reversal_is_not_an_exact_tangent_pair(self):
        point = [0, 0, 0, 1]
        left = [point] * 32 + [[-1, -1, 0, 1]] * 16
        right = [point] * 16 + [[1, 2, 0, 1]] * 16
        events = {0: (1, 0)}
        self.assertTrue(verify.corner_check([(left, right)], events, {0: {0: 1, 1: 2}}))
        self.assertFalse(
            verify.corner_check([(left, right)], events, {0: {0: 2, 1: 1}})
        )


if __name__ == "__main__":
    unittest.main()
