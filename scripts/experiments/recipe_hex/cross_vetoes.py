"""Independent vetoes on actual data, bypassing SHA-256 integrity guards."""

import unittest
import numpy as np
from src.exact.bernstein import Q
from src.exact.box_bounds import certify
from cross_archive import cells, sources, FIXTURE
from profiles import read
from facecheck import Incidence, kind
from rails import ROOT


class Veto(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stock = read(FIXTURE)
        cls.path = ROOT / "docs/results/recipe-cross-web/after.jsonl.gz"
        cls.inc = Incidence()
        for c, _ in cells(cls.path):
            cls.inc.add(c)
        cls.inc.close()

    def test_graph(self):
        # Alter a coefficient strictly interior to a composed wall face:
        # every adjacent volume and every boundary edge stays untouched.
        for name in ("lateral", "through", "bevel"):
            _, _, f, _ = next(
                v
                for v in self.inc.external.values()
                if kind(v[1]) == name and (name == "bevel" or max(v[2].shape) == 25)
            )
            prev = f[1, 1, 0]
            try:
                f[1, 1, 0] += Q(1, 10**18)
                with self.assertRaises((ValueError, AssertionError)):
                    sources(self.inc, self.stock, True)
            finally:
                f[1, 1, 0] = prev
        sources(self.inc, self.stock, True)

    def test_missing_hex(self):
        inc = Incidence()
        missing = False
        for c, _ in cells(self.path):
            if not missing and not c.boundary:
                missing = True
            else:
                inc.add(c)
        self.assertTrue(missing)
        with self.assertRaises(AssertionError):
            inc.close()

    def test_internal_gap(self):
        inc = Incidence()
        with self.assertRaisesRegex(ValueError, "face mismatch"):
            changed = False
            for c, _ in cells(self.path):
                if not changed and not c.boundary:
                    c.net[-1, 1, 1, 0] += Q(1, 10**18)
                    changed = True
                inc.add(c)

    def test_weights_and_orientation(self):
        c, _ = next(cells(self.path))
        certify(c.net)
        with self.assertRaises(ValueError):
            certify(np.flip(c.net, axis=1), limit=1)
        c.net[1, 1, 1, 3] = Q(0)
        with self.assertRaisesRegex(ValueError, "weight"):
            certify(c.net)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    unittest.main()
