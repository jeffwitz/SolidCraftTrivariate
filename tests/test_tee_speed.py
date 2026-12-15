"""Two adjacent receiving spans and a tilted neighbouring extrusion."""

import unittest
import numpy as np
from test_affine_space import grid
from tee_speed import remap, inspect, slide, contrast


def fixture(angle, axis, offset, scale, shear=0):
    cells = []
    for i in range(3):
        q = grid(*[np.linspace(0, 1, 3)] * 3)
        if i == 0:
            q[:, 0] -= 1
            q[:, 1] += angle * q[:, 0]
            q[:, 2] += shear * q[:, 0]
        if i == 2:
            q[:, 1] += 1
        xyz = scale * np.roll(q, axis, axis=1) + offset
        cells.append(
            dict(
                native_parent_id=int(i > 0),
                field_xyz=xyz.tolist(),
                field_weights=[1.0] * 27,
                field_degrees=[2] * 3,
                domain=[[0, 1], [0.5, 1] if i == 2 else [0, 0.5], [0, 1]],
            )
        )
    return cells


def probe(cells):
    return inspect(cells, (0, 0, 1), (1, 0, 0), {}, 2, 1, 1)


class Tee(unittest.TestCase):
    def test_slide(self):
        rng = np.random.default_rng(349217)
        for i in range(50):
            speed = 10 ** rng.uniform(-1, 5.5)
            d = probe(
                fixture(speed, i % 3, rng.normal(size=3), 10 ** rng.uniform(-1, 1))
            )
            self.assertAlmostEqual(d["speed"] / speed, 1, places=7)
            self.assertAlmostEqual(d["moved_quality"], 1 / np.hypot(1, speed), places=7)
            self.assertEqual(d["status"], "receiver quality loss")
            widths = rng.uniform(0.1, 2, size=2)
            y = np.linspace(-widths[0], widths[1], 101)
            for x in [0, 1 / (1 + speed), 1]:
                v = remap(x, y, speed, *widths)
                np.testing.assert_allclose(v[[0, -1]], y[[0, -1]])
                self.assertTrue(np.all(np.diff(v) > 0))
                if x in (0, 1):
                    np.testing.assert_allclose(v, y)

    def test_contrast(self):
        for axis in range(3):
            c = fixture(2, axis, 3, 7)
            report = contrast(c, ((0, 0, 1), (1, 0, 0), {}, None))
            self.assertAlmostEqual(report["mismatch"], 2 / np.sqrt(5))
            np.testing.assert_allclose(report["quality"], [1 / np.sqrt(5), 1])

    def test_refusal(self):
        self.assertEqual(
            probe(fixture(1, 0, 0, 1, 0.1))["status"], "incompatible edge jet"
        )
        with self.assertRaises(ValueError):
            slide(1, -1)
        with self.assertRaises(ValueError):
            probe(fixture(-1, 0, 0, 1))
        cells = fixture(1, 0, 0, 1)
        cells[2]["native_parent_id"] = 3
        with self.assertRaises(ValueError):
            probe(cells)
