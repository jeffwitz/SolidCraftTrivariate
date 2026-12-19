import unittest
import numpy as np
from material_solve import Field, elastic
from trace_lift import stiffness


class Trial(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(42)
        x = rng.uniform(-2, 2, (180, 3))
        self.field = Field(dict(x=x, tips=np.array([[4.0, 0.0]]), h=1.0))
        self.pts = rng.uniform(-0.6, 0.6, (64, 3))

    def values(self, p):
        field = self.field
        row, ids, _, g = field.block(p)
        out = np.zeros((len(p), field.n, 4))
        out[row, ids] = g
        return out

    def test_quadratic(self):
        x = self.field.s
        a = self.values(self.pts)
        z = np.einsum("ijk,j->ik", a, x[:, 0] * x[:, 2])
        r, s, t = self.pts.T
        np.testing.assert_allclose(
            z, np.column_stack([r * t * t, t * t, s * 0, 2 * r * t]), atol=1e-12
        )
        p = self.pts.copy()
        p[:, 2] = 0
        self.assertTrue((self.values(p)[:, :, 0] == 0).all())

    def test_difference(self):
        p = self.pts
        g = self.values(p)
        for i, e in enumerate(np.eye(3) * 1e-5):
            d = (self.values(p + e) - self.values(p - e))[:, :, 0] / 2e-5
            np.testing.assert_allclose(d, g[:, :, i + 1], atol=1e-9)

    def test_stiffness(self):
        mat = dict(young_mpa=100.0, poisson=0.26)
        g = self.values(self.pts)[:, :, 1:]
        w = np.linspace(0.1, 2, len(g))
        exact = stiffness(g, w, mat)
        a = elastic(*self.field.assemble(np.column_stack((self.pts, w))), mat).toarray()
        np.testing.assert_allclose(exact, a, atol=1e-12)

    def test_rank(self):
        self.field.s[:, 2] = 0
        with self.assertRaises(ValueError):
            self.values(self.pts)


if __name__ == "__main__":
    unittest.main()
