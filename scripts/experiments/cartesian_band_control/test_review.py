"""Check the post-review archive without invoking FEM or chart inversion."""

import json
from pathlib import Path
import unittest
import numpy as np
from material_intervals import REF
from bands import Band
from material_intervals import inputs
from review_checks import ARCHIVE, seam_lower, sensitivity


def mises(s):
    dev = s - np.trace(s, axis1=-2, axis2=-1)[..., None, None] * np.eye(3) / 3
    return np.sqrt(1.5 * np.sum(dev**2, axis=(-1, -2)))


class Review(unittest.TestCase):
    def test_midpoint(self):
        f = np.array([2.0, 1.0])
        result = sensitivity(f, f + [3, 0], f + [1, 0], f + [0, 4])
        self.assertAlmostEqual(result["margin"], 2 / np.sqrt(5))
        self.assertAlmostEqual(result["projection"], 0.0)

    def test_seam(self):
        d = inputs()[0]
        for clear in (False, True):
            b = Band(d, clear)
            point = b.plane(np.array([0.5]), np.array([0.25]), True)[0][0]
            self.assertEqual(seam_lower(b, point), 0)

    def test_mesh_and_split(self):
        data = json.loads(Path("review.json").read_text())
        xyz = np.load(REF / "stresses.npz")["xyz"]
        orig = mises(np.load(REF.parent / "dirichlet-crossing/stresses.npz")["Uref"])
        second = np.load("platen-stress.npy")
        self.assertEqual(data["fem_L4"]["free"], 583488)
        fields = {
            **np.load(REF.parent / "native-offset-thb/stresses.npz"),
            **np.load(ARCHIVE / "cartesian.npz"),
        }
        primary = []
        for ij, row in zip(np.ndindex(2, 2), data["lines"], strict=True):
            f, g = orig[ij], mises(second[ij])
            x = xyz[ij]
            np.testing.assert_array_equal(x[f.argmax()], row["peak"])
            mask = np.sum((x - row["peak"]) ** 2, axis=1) <= 0.25
            for q in ("6", "9"):
                c = row[q]
                self.assertEqual(mask.sum(), c["inside"])
                for name in ("bulk", "cart", "offset"):
                    raw = fields[name + "Yq" + q][ij]
                    self.assertAlmostEqual(
                        c[name]["vm"],
                        np.linalg.norm(mises(raw) - g) / np.linalg.norm(g),
                    )
                    self.assertAlmostEqual(
                        c[name]["tensor"],
                        np.linalg.norm(raw - second[ij]) / np.linalg.norm(second[ij]),
                    )
                a, b = (mises(fields[n + "Yq" + q][ij]) for n in ("cart", "offset"))
                ac, bc = (a - f) ** 2, (b - f) ** 2
                self.assertAlmostEqual(
                    c["margin"],
                    (ac.sum() - bc.sum())
                    / (2 * np.linalg.norm(a - b) * np.linalg.norm(f)),
                )
                for v, sel in zip(c["cart_to_offset"], (mask, ~mask), strict=True):
                    self.assertAlmostEqual(
                        v, (ac[sel].sum() - bc[sel].sum()) / ac.sum()
                    )
                if ij[1] == 0:
                    primary.extend(
                        np.linalg.norm(a - t) > np.linalg.norm(b - t) for t in (f, g)
                    )
        self.assertEqual(all(primary), data["primary_ordering_retained"])


if __name__ == "__main__":
    unittest.main()
