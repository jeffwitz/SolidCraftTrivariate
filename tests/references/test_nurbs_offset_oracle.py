#!/usr/bin/env python3
"""Focused checks for the independent NURBS offset corpus and source oracle."""
import copy
import json
import unittest
from fractions import Fraction as F
from pathlib import Path

import nurbs_offset_oracle as oracle


HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "nurbs_offset_corpus.json").read_text())


class NurbsOffsetOracleTests(unittest.TestCase):
    def test_degree_three_and_five_nonuniform_control_nets(self):
        self.assertEqual(len(CORPUS["cases"]), 12)
        self.assertEqual({case["degree"] for case in CORPUS["cases"]}, {3, 5})
        for case in CORPUS["cases"]:
            with self.subTest(case=case["source_id"]):
                spans = oracle.validate_case(case)
                self.assertEqual(len(spans), 4)
                self.assertEqual(spans[0]["interval"][0], F(case["domain"][0]))
                self.assertEqual(spans[-1]["interval"][1], F(case["domain"][1]))
                self.assertGreater(len({int(row[2]) for row in case["controls"]}), 1)
                self.assertTrue(all(F(row[2]) > 0 for row in case["controls"]))

    def test_c0_c1_c2_multiplicities_for_both_degrees(self):
        for degree in (3, 5):
            cases = [case for case in CORPUS["cases"] if case["degree"] == degree]
            nominal = {item["nominal_continuity"] for case in cases
                       for item in case["continuity_at_knots"]}
            self.assertTrue({0, 1, 2}.issubset(nominal))
            for case in cases:
                report = oracle.check_case(case)
                self.assertEqual(report["span_count"], 4)

    def test_c0_c1_c2_jets_are_checked_from_extracted_source_spans(self):
        for case in CORPUS["cases"]:
            spans = oracle.extract_bezier_spans(case)
            for knot_info in case["continuity_at_knots"]:
                knot = F(knot_info["value"])
                left = next(span for span in spans if span["interval"][1] == knot)
                right = next(span for span in spans if span["interval"][0] == knot)
                order = knot_info["nominal_continuity"]
                self.assertEqual(
                    oracle.bezier_endpoint_jet(left["controls"], left["interval"], order, at_right=True),
                    oracle.bezier_endpoint_jet(right["controls"], right["interval"], order, at_right=False),
                )

    def test_source_curve_and_offset_match_independent_exact_circle_data(self):
        report = [oracle.check_case(case) for case in CORPUS["cases"]]
        self.assertEqual(sum(row["cox_de_boor_extraction_checks"] for row in report), 432)
        self.assertEqual(sum(row["nurbs_offset_fraction_checks"] for row in report), 280)
        self.assertTrue(all(row["cox_de_boor_extraction_checks"] ==
                            4 * (2 * row["degree"] + 1) for row in report))

    def test_closed_circle_and_reversed_orientation_fixture(self):
        forward = next(c for c in CORPUS["cases"] if c["source_id"] == "closed-circle-p3-forward")
        reverse = next(c for c in CORPUS["cases"] if c["source_id"] == "closed-circle-p3-reverse")
        self.assertEqual(oracle.evaluate_nurbs(forward, 0)[0], oracle.evaluate_nurbs(forward, 10)[0])
        self.assertEqual(oracle.evaluate_nurbs(reverse, 0)[0], oracle.evaluate_nurbs(reverse, 10)[0])
        for parameter in (F(1, 7), F(3, 2), F(27, 4), F(19, 2)):
            self.assertEqual(oracle.evaluate_nurbs(forward, parameter)[0],
                             oracle.evaluate_nurbs(reverse, 10-parameter)[0])

    def test_native_report_schema_is_complete_and_fail_closed(self):
        cases = CORPUS["cases"]
        invalid = CORPUS["invalid_cases"]
        with self.assertRaisesRegex(AssertionError, "schema"):
            oracle.check_native({}, cases, invalid)
        with self.assertRaisesRegex(AssertionError, "missing native outcomes"):
            oracle.check_native({"schema": "planar-nurbs-offset-native-v1",
                                "case_count": 0, "results": []}, cases, invalid)
        duplicate = {"schema": "planar-nurbs-offset-native-v1", "case_count": 2,
                     "results": [{"source_id": cases[0]["source_id"]},
                                 {"source_id": cases[0]["source_id"]}]}
        with self.assertRaisesRegex(AssertionError, "duplicate"):
            oracle.check_native(duplicate, cases, invalid)

    def test_nonuniform_knots_and_positive_weight_input_are_required(self):
        case = copy.deepcopy(CORPUS["cases"][0])
        case["controls"][2][2] = 0
        with self.assertRaisesRegex(ValueError, "strictly positive"):
            oracle.validate_case(case)
        case = copy.deepcopy(CORPUS["cases"][0])
        case["knots"] = [0, 0, 0, 0, 10, 10, 10, 10, 30, 30, 30]
        with self.assertRaisesRegex(ValueError, "knot/control count mismatch|nonuniform|clamped"):
            oracle.validate_case(case)
        invalid = CORPUS["invalid_cases"][0]
        with self.assertRaisesRegex(ValueError, "multiplicity"):
            oracle.validate_case(invalid)


if __name__ == "__main__":
    unittest.main()
