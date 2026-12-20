"""Independent checks of the fitted-field extraction and stress diagnostics."""

import unittest
import numpy as np
from test_field import pair
from space import Space
from nesting import inclusion, uniform
from maps import Field, affine_control, transforms, tabulate, nodes, MU
from compare import invariant
from readout import locate
from jumps import indicators


class TestTransfer(unittest.TestCase):
    def test_inclusion_and_clamp(self):
        mesh = pair(True)
        a = Space(mesh, [0, 0])
        b = Space(mesh, [1, 0])
        c = Space(mesh, [2, 1])
        for lev in range(3):
            self.assertEqual(Space(mesh, [lev, lev]).nfree, uniform(a, lev))
        for u, v in [(a, b), (b, c), (a, c)]:
            self.assertTrue(inclusion(u, v)["clamp_preserved"])
        with self.assertRaises(ValueError):
            inclusion(b, a)
        # Break just one fine coefficient, not its associated vertex.
        ids, t = c.maps[0]
        k = np.argmax(t.sum(axis=0))
        t[len(t) // 2, k] += 0.125
        with self.assertRaises((ValueError, AssertionError)):
            inclusion(a, c)

    def test_nonaffine_extraction(self):
        # Compare actual assembly gradients to differences of direct evaluations,
        # including a coarse/fine face next to a clamped, non-polynomial volume.
        rng = np.random.default_rng(42)
        mesh = pair(True)
        s = Space(mesh, [2, 1])
        u = rng.normal(size=(s.n, 3))
        u[~s.free] = 0
        f = Field(s, u)
        for e in range(2):
            n = 2 ** s.levels[e]
            for sub, ids, t in transforms(s, e):
                g, _ = tabulate(mesh.nets[e], f.c[e], n, sub, 2, t)
                points = (nodes(2, 3)[0] + sub) / n
                y, j, v, h = f.evaluate(e, points)
                np.testing.assert_allclose(u[ids].T @ g, h, atol=1.0e-11)
                dx = np.eye(3) * 1.0e-6
                du = np.stack(
                    [
                        (f.evaluate(e, points + d)[2] - f.evaluate(e, points - d)[2])
                        / 2.0e-6
                        for d in dx
                    ],
                    axis=-1,
                )
                np.testing.assert_allclose(h @ j, du, atol=2.0e-8)
                for side, name in mesh.tags[e].items():
                    if name == "base":
                        p = points.copy()
                        p[:, side[0]] = side[1]
                        np.testing.assert_allclose(
                            f.evaluate(e, p)[2], 0.0, atol=1.0e-13
                        )

    def test_bilateral_tractions(self):
        mesh = pair(True)
        s = Space(mesh, [0, 1])
        xyz = affine_control(s)
        x = xyz @ np.array([[0.03, 0.01, 0], [0, 0.01, 0], [0, 0, 0.01]])
        mark, info = indicators(Field(s, x))
        self.assertLess(info["max_mpa"], 1.0e-9)
        self.assertLess(np.linalg.norm(mark), 1.0e-15)
        mesh = pair(False)
        s = Space(mesh, [0, 1])
        xyz = affine_control(s)
        shear = np.zeros_like(xyz)
        shear[:, 1] = np.maximum(xyz[:, 0] - 1, 0)
        m, stats = indicators(Field(s, shear))
        self.assertAlmostEqual(stats["rms_mpa"], MU)
        np.testing.assert_allclose(m, MU**2)

    def test_readback(self):
        m = pair(False)
        with self.assertRaises(ValueError):
            locate(m, np.array([[3.0, 0.0, 0.0]]))
        _, _, r = locate(m, np.array([[1.0, 0.2, 0.3]]))
        self.assertEqual(r["ties"], 1)
        shear = np.array([[0.0, 2.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
        self.assertAlmostEqual(invariant(shear), np.sqrt(12.0))
        shear[1, 0] += 1
        with self.assertRaises(ValueError):
            invariant(shear)


if __name__ == "__main__":
    unittest.main()
