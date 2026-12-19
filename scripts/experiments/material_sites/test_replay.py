"""Independent checks of the material approximation and reconstructed atlas."""

from copy import deepcopy
import unittest
import numpy as np
from prepare_chord import transfer
from verify_faces import audit
from material_solve import Field


class Replay(unittest.TestCase):
    def test_faces(self):
        x = np.indices((4, 4, 4)).reshape(3, -1).T
        p = dict(
            id="arbitrary",
            shape=[4] * 3,
            degrees=[3] * 3,
            controls=np.column_stack((x, np.ones(len(x), int))).tolist(),
            knots=[[[0, 1]] * 4 + [[1, 1]] * 4] * 3,
        )
        q = deepcopy(p)
        q["controls"][21][0] += 1
        self.assertEqual(audit(p, q), 0.0)
        q["controls"][5][0] += 1
        with self.assertRaises(ValueError):
            audit(p, q)

    def test_rails(self):
        a = {"domain": [[0, 1]] * 3, "native_parent_id": "a"}
        b = dict(a, rails=[], u_mm=[9])
        self.assertNotIn("u_mm", transfer([a], [b])["sampled_cells"][0])
        b["native_parent_id"] = "b"
        with self.assertRaises(ValueError):
            transfer([a], [b])

    def test_cutoff_and_scale(self):
        rng = np.random.default_rng(42)
        pts = rng.uniform(-1, 1, (180, 3))
        pts[-1] = [3, 0, 0.4]
        x = np.array([[-0.001, 0, 0.4], [0, 0, 0.4], [0.001, 0, 0.4], [0.01, 0, 0.4]])

        def basis(scale):
            field = Field(
                dict(
                    x=pts * scale,
                    tips=np.array([[4.0, 0.0]]) * scale,
                    h=scale,
                    width=scale / 0.60,
                )
            )
            r, i, _, g = field.block(x * scale)
            a = np.zeros((len(x), len(pts), 4))
            a[r, i] = g
            a[:, :, 0] /= scale
            return a

        a = basis(1.0)
        np.testing.assert_allclose(a, basis(3.0), atol=2e-13)
        self.assertFalse(a[:2, -1].any())
        self.assertGreater(np.linalg.norm(a[-1, -1]), 0.0)
        self.assertLess(np.linalg.norm(a[2, -1]), 0.005 * np.linalg.norm(a[-1, -1]))


if __name__ == "__main__":
    unittest.main()
