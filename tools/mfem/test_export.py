"""Refusals before MFEM reads a malformed, partial or incompatible Q2 view."""

import copy
import unittest
from collections import defaultdict
from fractions import Fraction
from qualification import affine_case
from supports import verify_supports
from export_mesh import export, propagate


class ExportTests(unittest.TestCase):
    def setUp(self):
        self.body = affine_case(1)[0]
        self.original = copy.deepcopy(self.body)

    def test_exact_oriented_pair(self):
        mesh, boundary = export(self.body)
        self.assertIn("elements\n2\n", mesh)
        self.assertEqual(len(boundary), 10)
        self.assertEqual(self.original, self.body)

    def test_omitted_or_repeated_boundary(self):
        for add in (True, False):
            m = copy.deepcopy(self.body)
            if add:
                m["boundary_faces"].append(m["boundary_faces"][0])
            else:
                m["boundary_faces"].pop()
            with self.assertRaisesRegex(ValueError, "patch sides"):
                export(m)

    def test_unshared_dof(self):
        a, b = self.body["c0_faces"][0]["local_node_pairs"][0]
        self.body["cells"][1]["scalar_dofs"][b] += 100
        with self.assertRaisesRegex(ValueError, "unshared"):
            export(self.body)

    def test_unequal_geometry(self):
        a, b = self.body["c0_faces"][0]["local_node_pairs"][2]
        self.body["cells"][0]["controls_homogeneous"][a][0] += 1
        with self.assertRaisesRegex(ValueError, "nonidentical"):
            export(self.body)

    def test_nonconstant_projective_scale(self):
        a, b = self.body["c0_faces"][0]["local_node_pairs"][3]
        net = self.body["cells"][0]["controls_homogeneous"]
        net[a] = [v * 7 for v in net[a]]
        with self.assertRaisesRegex(ValueError, "trace gauges"):
            export(self.body)

    def test_free_component_and_single_component_support(self):
        for r in (
            {"supports": []},
            {"supports": [{"patch": 0, "side": "u0", "components": [2]}]},
        ):
            with self.assertRaisesRegex(ValueError, "rigid motions"):
                verify_supports(self.body, r)
        verify_supports(
            self.body,
            {"supports": [{"patch": 0, "side": "u0", "components": [0, 1, 2]}]},
        )

    def test_nontrivial_gauge_cycle(self):
        graph = defaultdict(list)
        for a, b, r in [(0, 1, 2), (1, 2, 3), (2, 0, Fraction(1, 5))]:
            graph[a].append((b, r))
            graph[b].append((a, 1 / Fraction(r)))
        with self.assertRaisesRegex(ValueError, "cycle"):
            propagate(graph, range(3))


if __name__ == "__main__":
    unittest.main()
