"""Independent two-block trace, inverse and refusal checks."""

import unittest
from itertools import product
import numpy as np
from check import contacts, fitted, prepare, sensitivity, evaluate_field


def blocks():
    box = [[0, 1]] * 3
    cells = []
    parents = []
    walls = []
    joins = {}
    for i in range(2):
        name = str(i)
        p = dict(
            id=name,
            degrees=[1] * 3,
            shape=[2] * 3,
            knots=[[[0, 1]] * 2 + [[1, 1]] * 2] * 3,
            controls=[[x + i, y, z, 1] for x, y, z in product(range(2), repeat=3)],
        )
        c = dict(domain=box, native_parent_id=name)
        prepare(p, c)
        c["u_mm"] = [[i * (x - i), 0, 0] for x, y, z in c["field_xyz"]]
        cells.append(c)
        parents.append(p)
        for k, t in product(range(3), range(2)):
            side = dict(
                parent=name, axis=k, upper=bool(t), domain=[[[0, 1], [1, 1]]] * 2
            )
            if k == 0 and t != i:
                joins[["first", "second"][i]] = side
            else:
                walls.append(dict(region=side))
    joins["orientation"] = dict(flip_first=False, flip_second=False, swap=False)
    return dict(parents=parents, boundary_regions=walls, interfaces=[joins]), cells


class Test(unittest.TestCase):
    mat = dict(young_mpa=1.0, poisson=0.0)

    def test_patch(self):
        body, cells = blocks()
        for c in cells:
            c["u_mm"] = c["field_xyz"]
        s, sample = fitted(
            body, cells, np.array([[0.4, 0.7, 0.2], [1.2, 0.1, 0.4]]), self.mat
        )
        np.testing.assert_allclose(s, [np.eye(3)] * 2, atol=1e-12)
        self.assertTrue(contacts(body, cells, sample, self.mat)["passed"])

    def test_jump(self):
        body, cells = blocks()

        def field(c, x, m):
            return evaluate_field(c, x, m, stresses=True, trace=True)

        r = contacts(body, cells, field, self.mat)
        self.assertFalse(r["passed"])
        self.assertAlmostEqual(r["tensor"], 1.0)
        self.assertAlmostEqual(r["traction"], 1.0)
        self.assertAlmostEqual(r["max_u_mm"], 0.0)

    def test_no_extension(self):
        body, cells = blocks()
        with self.assertRaisesRegex(ValueError, "missing"):
            fitted(body, cells, np.array([[2.1, 0.4, 0.7]]), self.mat)

    def test_sensitivity(self):
        s = np.zeros((2, 2, 1, 3, 3))
        s[..., 0, 0] = 1
        self.assertFalse(sensitivity(s * 1.03, s, 1.0, 1.0)["passed"])
        self.assertFalse(sensitivity(s, s, 1.01, 1.0)["passed"])
        self.assertTrue(sensitivity(s, s, 1.0, 1.0)["passed"])


if __name__ == "__main__":
    unittest.main()
