"""Refusals before MFEM reads a native multipatch with a separate Q2 field."""

import copy
import unittest

from native_geometry import build_mesh
from qualification_polynomial import mixed_case


class PolynomialGeometryTests(unittest.TestCase):
    def setUp(self):
        case, self.body, self.mapping = mixed_case(1)
        self.selection = case[2]

    def mesh(self):
        return build_mesh(self.body, self.mapping, self.selection)

    def test_patch_ordinals_and_immutability(self):
        before = copy.deepcopy(self.body)
        expected = self.mesh()
        self.body["parents"].reverse()
        self.assertEqual(self.mesh(), expected)
        self.body["parents"].reverse()
        self.assertEqual(before, self.body)

    def test_missing_boundary_region(self):
        self.body["boundary_regions"].pop()
        with self.assertRaisesRegex(ValueError, "boundary and interface"):
            self.mesh()

    def test_partial_interface(self):
        self.body["interfaces"][0]["first"]["domain"] = [
            [[0, 1], [1, 1]],
            [[0, 1], [1, 2]],
        ]
        with self.assertRaisesRegex(ValueError, "partial interface"):
            self.mesh()

    def test_incomplete_outer_face(self):
        r = self.body["boundary_regions"][0]["region"]
        r["domain"] = [[[0, 1], [1, 1]], [[0, 1], [3, 4]]]
        with self.assertRaisesRegex(ValueError, "incomplete native boundary"):
            self.mesh()

    def test_incompatible_interface(self):
        self.body["parents"][1]["controls"][0][0] += 1
        with self.assertRaisesRegex(ValueError, "incompatible oriented"):
            self.mesh()

    def test_incomplete_support(self):
        self.selection["supports"][0]["components"] = [0, 2]
        with self.assertRaisesRegex(ValueError, "fully clamped"):
            self.mesh()

    def test_nonpositive_weight(self):
        self.body["parents"][0]["controls"][0][3] = 0
        with self.assertRaisesRegex(ValueError, "positive"):
            self.mesh()
