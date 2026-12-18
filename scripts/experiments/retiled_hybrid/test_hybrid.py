"""Independent checks of the coupled blocks and the rational field jets."""

import unittest

import numpy as np
from bubbles import af, jet
from condense import condensed, coupling
from couple import Coupled
from material_solve import elastic
from scipy.sparse import csr_matrix
from trace_lift import stiffness


def box():
    p = af.grid(*([np.linspace(0, 1, 3)] * 3))
    u, v, w = p.T
    x = np.stack((2 * u / (1 + u), v, w), 1)
    return dict(field_weights=1 + u, field_degrees=[2] * 3, field_xyz=x, rails=[])


class Check(unittest.TestCase):
    def test_reaction(self):
        from condense import resultant

        load = np.array([[0, 0, 3.0, 1.0], [0, 2, 7.0, 2.0]])
        f = {"rot": np.eye(3)}
        force = resultant(f, np.array([0, 0, -17.0]), load, [0, 0, -1])
        np.testing.assert_array_equal(force, [0.0, 0.0, -3.0])

    def test_direct(self):
        from condense import direct
        from scipy.sparse import eye

        x, beta = direct(
            eye(3, format="csr"),
            np.ones(3),
            0.25 * eye(3, format="bsr"),
            np.eye(3)[None],
        )
        np.testing.assert_allclose(x, 16 / 15)
        np.testing.assert_allclose(beta, -4 / 15)

    def test_faces(self):
        c = box()
        t = af.grid(*([np.linspace(0, 1, 7)] * 2))
        for k in range(3):
            for s in [0, 1]:
                b, g, _ = jet(c, np.insert(t, k, s, axis=1))
                self.assertFalse(b.any() or g.any())
        c["rails"] = [{}]
        b, g, _ = jet(c, np.full((1, 3), 0.5))
        self.assertFalse(b.any() or g.any())

    def test_rational_gradient(self):
        c = box()
        t = np.random.default_rng(744).uniform(0.05, 0.95, (100, 3))
        b, g, _ = jet(c, t)
        truth = (4 * t * (1 - t)).prod(1) ** 2 * 1.5 / (1 + t[:, 0])
        grad = 2 * truth[:, None] * (1 - 2 * t) / (t * (1 - t))
        grad[:, 0] -= truth / (1 + t[:, 0])
        grad[:, 0] *= (1 + t[:, 0]) ** 2 / 2
        np.testing.assert_allclose(truth, b, atol=1e-13)
        np.testing.assert_allclose(grad, g, atol=1e-12)

    def test_energy_blocks(self):
        rng = np.random.default_rng(171)
        xyz = rng.uniform(-2, 2, (70, 3))
        field = Coupled(dict(x=xyz, tips=np.array([[4.0, 0.0]]), h=1.0))
        field.active = False
        x = rng.uniform(-0.45, 0.45, (64, 3))
        w = rng.random(64)
        rows, ids, _, gs = field.block(x)
        grads = np.zeros((len(x), len(xyz) + 2, 3))
        grads[rows, ids] = gs[:, 1:]
        t = rng.random((64, 3))
        g = jet(box(), t)[1]
        keys = np.repeat([-1, 0, 1], [9, 27, 28])
        g[:9] = 0
        grads[9:36, -2] = g[9:36]
        grads[36:, -1] = g[36:]
        mat = {"poisson": 0.29, "young_mpa": 30.0}
        exact = stiffness(grads, w, mat)
        field.points = np.column_stack((x, w, keys, g))
        field.active = True
        field.cross = {}
        field.offset = 0
        field.diag = np.zeros((2, 3, 3))
        graph, m = field.assemble(field.points)
        glob = elastic(graph, m, mat).toarray()
        keys = [(i, j) for j, d in field.cross.items() for i in d]
        i, j = np.array(keys).T
        c, d = coupling(
            i,
            j,
            np.array([field.cross[y][z] for z, y in keys]),
            field.diag,
            len(xyz),
            mat,
        )
        np.testing.assert_allclose(glob, exact[:-6, :-6], atol=1e-12)
        np.testing.assert_allclose(c.toarray(), exact[:-6, -6:], atol=1e-12)
        for j in [0, 1]:
            i = 3 * (len(xyz) + j)
            np.testing.assert_allclose(d[j], exact[i : i + 3, i : i + 3], atol=1e-12)
        # Regularize only the synthetic rank-deficient test matrix.
        exact += np.eye(len(exact))
        k = exact[:-6, :-6]
        b = rng.normal(size=len(k))
        inv = lambda v: np.linalg.solve(k, v)
        x, beta = condensed(csr_matrix(k), b, c, d + np.eye(3), inv, inv(b))
        ans = np.linalg.solve(exact, np.r_[b, np.zeros(6)])
        np.testing.assert_allclose(np.r_[x, beta], ans, atol=1e-10)


if __name__ == "__main__":
    unittest.main()
