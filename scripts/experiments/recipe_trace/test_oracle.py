"""Group identity, old-vs-new isolation and controls on unrounded gates."""

import json
import unittest
import numpy as np
from oracle_score import GROUPS, groups, panel_comparison
from oracle_sites import build, Floor, read, FIXTURE


class OracleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.a, cls.guide = build(Floor(read(FIXTURE), archive=True))

    def test_strict_sets(self):
        self.assertEqual(self.guide["wire"].shape, (34 * 129, 2))
        for name in ("old", "fresh"):
            self.assertEqual(sum(m.sum() for _, m in groups(self.a, name)), 1632)
        changed = self.a["group"].copy()
        changed[-1] = GROUPS[-1]
        with self.assertRaises(ValueError):
            list(groups(dict(self.a, group=changed), "fresh"))

    def test_pairs_not_pooled(self):
        u = np.ones((3264, 3))
        a = np.tile(np.diag([1.0, 2.0, 4.0]), (3264, 1, 1))
        b = 1.09 * a
        c = 1.045 * a
        c[1632:] = 1.06 * a[1632:]
        fields = {
            load: {k: (x, u) for k, x in zip(("L4", "L5", "N0", "N1"), (b, a, c, a))}
            for load in "PU"
        }
        for name, expected in [("fresh", False), ("old", True)]:
            result = panel_comparison(self.a, fields, {}, name)
            self.assertEqual(json.loads(json.dumps(result, allow_nan=False)), result)
            self.assertEqual(result["improved"], expected)
            self.assertEqual(result["spread"]["new"]["resolved"], int(expected) * 16)
            self.assertEqual(result["spread"]["cross"]["median"], 0.0)
