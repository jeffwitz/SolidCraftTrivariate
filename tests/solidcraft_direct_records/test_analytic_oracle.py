"""Guard the closed-form expectations for the SolidCraft record probes."""

import sys
import unittest
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "references"))

from design_brep_analytic_oracle import build_manifest  # noqa: E402


def exact_pair(measure):
    return Fraction(measure["rational_part"]), Fraction(measure["pi_coefficient"])


class AnalyticRecordOracleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = {case["case"]: case for case in build_manifest()["cases"]}

    def test_closed_form_volumes_and_boundary_areas(self):
        expected = {
            "R1.1": ((1, 0), (6, 0)),
            "R1.2": ((3408, 0), (1720, 0)),
            "R1.3": ((3696, 0), (1600, 0)),
            "R1.4": ((0, 300), (0, 170)),
            "R1.5": ((4800, -300), (1760, 70)),
        }
        for case_id, (volume, area) in expected.items():
            with self.subTest(case=case_id):
                case = self.cases[case_id]
                self.assertEqual(exact_pair(case["volume_mm3"]), tuple(map(Fraction, volume)))
                self.assertEqual(exact_pair(case["surface_area_mm2"]), tuple(map(Fraction, area)))
                self.assertEqual(exact_pair(case["face_area_groups"]["total"]), tuple(map(Fraction, area)))

    def test_canonical_design_topology_obeys_euler_identity(self):
        expected = {
            "R1.1": (6, 12, 8, 0, 0),
            "R1.2": (10, 24, 16, 2, 1),
            "R1.3": (11, 24, 16, 1, 0),
            "R1.4": (3, 3, 2, 0, 0),
            "R1.5": (7, 15, 10, 2, 1),
        }
        for case_id, values in expected.items():
            with self.subTest(case=case_id):
                topology = self.cases[case_id]["canonical_design_counts"]
                actual = (
                    topology["faces"],
                    topology["edges"],
                    topology["vertices"],
                    topology["inner_face_loops"],
                    topology["genus"],
                )
                self.assertEqual(actual, values)
                self.assertTrue(self.cases[case_id]["euler_check"]["passes"])

    def test_edge_length_groups_and_totals_are_exact(self):
        expected = {
            "R1.1": {
                "outer_x_edges": (4, (1, 0)),
                "outer_y_edges": (4, (1, 0)),
                "outer_z_edges": (4, (1, 0)),
            },
            "R1.2": {
                "outer_x_edges": (4, (20, 0)),
                "outer_y_edges": (4, (16, 0)),
                "outer_z_edges": (4, (12, 0)),
                "opening_x_edges_top_and_bottom": (4, (6, 0)),
                "opening_y_edges_top_and_bottom": (4, (6, 0)),
                "through_wall_vertical_edges": (4, (12, 0)),
            },
            "R1.3": {
                "outer_x_edges": (4, (20, 0)),
                "outer_y_edges": (4, (16, 0)),
                "outer_z_edges": (4, (12, 0)),
                "pocket_opening_x_edges": (2, (6, 0)),
                "pocket_opening_y_edges": (2, (6, 0)),
                "pocket_floor_x_edges": (2, (6, 0)),
                "pocket_floor_y_edges": (2, (6, 0)),
                "pocket_vertical_edges": (4, (4, 0)),
            },
            "R1.4": {
                "circular_rim": (2, (0, 10)),
                "periodic_seam": (1, (12, 0)),
            },
            "R1.5": {
                "outer_x_edges": (4, (20, 0)),
                "outer_y_edges": (4, (20, 0)),
                "outer_z_edges": (4, (12, 0)),
                "circular_bore_rim": (2, (0, 10)),
                "periodic_seam": (1, (12, 0)),
            },
        }
        expected_totals = {
            "R1.1": (12, 0),
            "R1.2": (288, 0),
            "R1.3": (256, 0),
            "R1.4": (12, 20),
            "R1.5": (220, 20),
        }
        for case_id, groups in expected.items():
            with self.subTest(case=case_id):
                actual_groups = {
                    group["role"]: (group["count"], exact_pair(group["measure"]))
                    for group in self.cases[case_id]["edge_length_groups"]["groups"]
                }
                self.assertEqual(
                    actual_groups,
                    {role: (count, tuple(map(Fraction, pair))) for role, (count, pair) in groups.items()},
                )
                total = self.cases[case_id]["edge_length_groups"]["total"]
                self.assertEqual(exact_pair(total), tuple(map(Fraction, expected_totals[case_id])))

    def test_periodic_host_encoding_is_explicitly_unresolved(self):
        for case_id in ("R1.4", "R1.5"):
            with self.subTest(case=case_id):
                status = self.cases[case_id]["host_specific_topology"]["status"]
                self.assertIn("canonical counts", status)
                self.assertTrue(self.cases[case_id]["host_specific_topology"]["unknowns"])


if __name__ == "__main__":
    unittest.main()
