"""Aligned rational transverse jets with unequal cell thicknesses."""

from copy import deepcopy
import unittest
import numpy as np
from test_affine_space import pair
from affine_space import prepare, numbering, equations, matched_columns, basis, rule
from native_analysis.traction_jump import face_pairs


def cubic_pair(scale, offset, axis, weight, length, shear=0, taper=0):
    body, cells = pair(scale, offset, axis, weight)
    left = deepcopy(body["parents"][1])
    left["id"] = 0
    body["parents"][0] = left
    net = np.asarray(left["controls"])
    net[:, axis] -= scale * net[:, 3]
    left["controls"] = net.tolist()
    right = body["parents"][1]
    net = np.asarray(right["controls"])
    transverse = net[:, axis] - (offset[axis] + scale) * net[:, 3]
    j = (axis + 1) % 3
    y = (net[:, j] / net[:, 3] - offset[j]) / scale
    net[:, axis] += transverse * (length - 1 + taper * y)
    net[:, j] += shear * transverse
    right["controls"] = net.tolist()
    for p, c in zip(body["parents"], cells):
        prepare(p, c)
    pairs = list(face_pairs(body, cells))
    xyz, mixed = numbering(cells, pairs)
    assert not mixed
    return cells, pairs, xyz


class Matched(unittest.TestCase):
    def test_scaled_cubics(self):
        rng = np.random.default_rng(41322)
        for i in range(50):
            cells, pairs, xyz = cubic_pair(
                10 ** rng.uniform(-1, 1),
                rng.normal(size=3),
                i % 3,
                rng.uniform(0.1, 0.8),
                rng.uniform(1.25, 3),
            )
            self.assertFalse(equations(cells, pairs, len(xyz), True)[1])
            a, joins = equations(cells, pairs, len(xyz), True, True)
            self.assertEqual(len(joins), 1)
            self.assertEqual(a.shape[0], 12)
            self.assertLess(np.max(abs(a @ xyz)), 1e-10)
            # Independent trace samples on a random vector in the nullspace.
            from scipy.linalg import null_space

            z = null_space(a.toarray())
            coef = z @ rng.normal(size=z.shape[1])
            # For these extrusions W is independent of x. The uniform cubic
            # one-sided difference is exact on each normal line.
            l, r = [coef[c["scalar_dofs"]].reshape(4, 4, 3) for c in cells]
            x = [
                np.array(c["field_xyz"]).reshape(4, 4, 3, 3)[:, 0, 0, i % 3]
                for c in cells
            ]
            stencil = np.array([-11.0, 18.0, -9.0, 2.0])
            np.testing.assert_allclose(
                np.einsum("i,ijk->jk", -stencil[::-1], l) / np.ptp(x[0]),
                np.einsum("i,ijk->jk", stencil, r) / np.ptp(x[1]),
                atol=1e-8,
                rtol=1e-9,
            )
            g = []
            for t, c in zip((1, 0), cells):
                _, d, j = basis(c, np.insert(rule(5, 2)[0], 0, t, axis=1))
                g.append(coef[c["scalar_dofs"]] @ d @ np.linalg.inv(j))
            np.testing.assert_allclose(*g, atol=1e-9, rtol=1e-9)
            self.assertFalse(matched_columns(cells, pairs[0], 8))

    def test_refusals(self):
        for args in [dict(shear=0.01), dict(taper=0.01), dict(length=-1)]:
            cells, pairs, _ = cubic_pair(
                1, np.zeros(3), 0, 0.3, **{"length": 2, **args}
            )
            self.assertFalse(matched_columns(cells, pairs[0], 7))
