#!/usr/bin/env python3
"""Self-tests for the independent planar offset oracle."""
import copy
import json
import tempfile
import unittest
from fractions import Fraction as F
from pathlib import Path

import edge_offset_oracle as oracle


CORPUS = json.loads((Path(__file__).parent / "offset_corpus.json").read_text())


def translated(controls, dx, dy):
    out = []
    for xw, yw, zw, w in controls:
        xw, yw, zw, w = map(F, (xw, yw, zw, w))
        out.append([str(xw + dx * w), str(yw + dy * w), str(zw), str(w)])
    return out


def scaled(controls, scale):
    out = []
    for xw, yw, zw, w in controls:
        xw, yw, zw, w = map(F, (xw, yw, zw, w))
        out.append([str(scale * xw), str(scale * yw), str(scale * zw), str(w)])
    return out


class OffsetOracleTests(unittest.TestCase):
    def test_full_seeded_corpus_and_exact_rational_samples(self):
        self.assertGreaterEqual(len(CORPUS["cases"]), 50)
        reports = [oracle.check_case(case) for case in CORPUS["cases"]]
        self.assertEqual(len(reports), len(CORPUS["cases"]))
        self.assertEqual(len(reports[0]["exact_rational_sample_parameters"]), 7)

    def test_reported_exact_curve_perturbation_is_rejected(self):
        case = copy.deepcopy(CORPUS["cases"][0])
        bad = [row[:] for row in case["exact_offset_controls"]]
        bad[0][0] = str(F(bad[0][0]) + F(1, 1000000))
        with self.assertRaisesRegex(AssertionError, "reported exact sample mismatch"):
            oracle.check_case(case, {"exact_controls": bad, "kind": "Exact"})

    def test_claimed_approximation_cannot_pass_phase_one(self):
        case = CORPUS["cases"][3]
        with self.assertRaisesRegex(AssertionError, "does not admit approximation"):
            oracle.check_case(case, {"kind": "CertifiedApproximation"})

    def test_small_reported_epsilon_fails_sampled_diagnostic(self):
        case = CORPUS["cases"][0]
        result = {"kind": "Exact", "exact_controls": case["exact_offset_controls"],
                  "reported_epsilon": "1/100", "approximation": {
            "degree": 1, "controls": case["controls"]}}
        report = oracle.check_case(case, result)["approximation_diagnostic"]
        self.assertFalse(report["sampled_within_reported_epsilon"])
        self.assertFalse(report["is_certificate"])

    def test_reverse_orientation_and_side_swap_preserve_exact_locus(self):
        case = copy.deepcopy(CORPUS["cases"][0])
        reversed_case = copy.deepcopy(case)
        reversed_case["controls"] = list(reversed(case["controls"]))
        reversed_case["exact_offset_controls"] = list(reversed(case["exact_offset_controls"]))
        reversed_case["orientation"] = "right"
        oracle.check_case(reversed_case)
        for t in oracle.SAMPLE_PARAMETERS:
            self.assertEqual(oracle.exact_candidate_point(case["exact_offset_controls"], t),
                             oracle.exact_candidate_point(reversed_case["exact_offset_controls"], 1 - t))

    def test_translation_and_uniform_scale_commute_with_offset(self):
        case = CORPUS["cases"][0]
        shifted = copy.deepcopy(case)
        shifted["controls"] = translated(case["controls"], F(17, 3), F(-9, 7))
        shifted["exact_offset_controls"] = translated(case["exact_offset_controls"], F(17, 3), F(-9, 7))
        for t in oracle.SAMPLE_PARAMETERS:
            source = oracle.exact_candidate_point(case["exact_offset_controls"], t)
            moved = oracle.exact_candidate_point(shifted["exact_offset_controls"], t)
            self.assertEqual((moved[0] - source[0], moved[1] - source[1]), (F(17, 3), F(-9, 7)))
        for factor in (F(2), F(1, 2)):
            resized = copy.deepcopy(case)
            resized["controls"] = scaled(case["controls"], factor)
            resized["exact_offset_controls"] = scaled(case["exact_offset_controls"], factor)
            resized["offset"] = str(F(case["offset"]) * factor)
            for t in oracle.SAMPLE_PARAMETERS:
                base = oracle.exact_candidate_point(case["exact_offset_controls"], t)
                actual = oracle.exact_candidate_point(resized["exact_offset_controls"], t)
                self.assertEqual(actual, (factor * base[0], factor * base[1]))

    def test_invalid_parameter_domain_is_rejected(self):
        case = copy.deepcopy(CORPUS["cases"][0])
        case["domain"] = ["1", "0"]
        with self.assertRaisesRegex(ValueError, "strictly increasing"):
            oracle.check_case(case)

    def test_native_bridge_schema_and_missing_records_are_rejected(self):
        for payload, error in (
            ({"schema": "wrong", "cases": []}, "schema"),
            ({"schema": "planar-offset-native-results-v1", "cases": []}, "duplicate"),
        ):
            if payload["schema"] == "wrong":
                expected = "planar-offset-native-results-v1"
            else:
                payload["cases"] = [{"case_id": "dup", "kind": "Refused"},
                                     {"case_id": "dup", "kind": "Refused"}]
                expected = "duplicate"
            with tempfile.NamedTemporaryFile("w", encoding="utf-8") as temp:
                json.dump(payload, temp)
                temp.flush()
                with self.assertRaisesRegex(ValueError, expected):
                    oracle.load_results(temp.name)

    def test_missing_native_result_for_admitted_case_is_rejected(self):
        with self.assertRaisesRegex(AssertionError, "expected native Exact"):
            oracle.check_case(CORPUS["cases"][0], {"case_id": "unrelated", "kind": "Refused"})


if __name__ == "__main__":
    unittest.main()
