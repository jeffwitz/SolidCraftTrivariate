"""Replay versioned public-CLI evidence without running kernel production code."""

import hashlib
import json
import sys
import unittest
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
EVIDENCE = ROOT / "tests/solidcraft_direct_records/vrep_evidence"
REPORT_PATH = EVIDENCE / "vrep_report.json"
PLAN_PATH = ROOT / "tests/solidcraft_direct_records/v2_cli_validation_plan.json"
sys.path.insert(0, str(ROOT / "tests" / "solidcraft_direct_records"))
from run_v2_vrep_blackbox import check_model, transformed_case  # noqa: E402


class VrepCliEvidenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = json.loads(REPORT_PATH.read_text())
        cls.plan = json.loads(PLAN_PATH.read_text())
        cls.plan_cases = {case["id"]: case for case in cls.plan["positive_cases"]}

    def _replay(self, result, case, volume_scale=1):
        recipe_path = EVIDENCE / result["recipe_relative_path"]
        model_path = EVIDENCE / result["model_relative_path"]
        audit_path = EVIDENCE / result["audit_relative_path"]
        self.assertEqual(hashlib.sha256(recipe_path.read_bytes()).hexdigest(), result["recipe_sha256"])
        self.assertEqual(hashlib.sha256(model_path.read_bytes()).hexdigest(), result["model_sha256"])
        self.assertEqual(hashlib.sha256(audit_path.read_bytes()).hexdigest(), result["audit_json_sha256"])
        self.assertEqual(json.loads(recipe_path.read_text()), case["recipe"])
        checked = check_model(json.loads(model_path.read_text()), json.loads(audit_path.read_text()), case, volume_scale)
        for field in ("vrep_status", "blocks", "interfaces", "vrep_exterior_patches", "distinct_patch_lineage_keys", "lineage_keys", "vrep_volume_exact_mm3"):
            self.assertEqual(result[field], checked[field], field)

    def test_all_base_v2_runs_replay_exactly(self):
        self.assertEqual(len(self.report["cases"]), 4)
        for result in self.report["cases"]:
            with self.subTest(case=result["id"]):
                case = self.plan_cases[result["id"]]
                self.assertEqual(result["build_exit_code"], 0)
                self.assertEqual(result["audit_exit_code"], 0)
                self._replay(result, case)

    def test_all_twenty_invariance_runs_replay(self):
        self.assertEqual(len(self.report["invariance_variants"]), 20)
        volume_scales = {"cycle": 1, "reverse": 1, "translate": 1, "rotate90": 1, "scale2": 8}
        for result in self.report["invariance_variants"]:
            with self.subTest(case=result["case"], transform=result["transform"]):
                base = self.plan_cases[result["case"]]
                variant, scale = transformed_case(base, result["transform"])
                self.assertEqual(scale, volume_scales[result["transform"]])
                self._replay(result, variant, scale)

    def test_typed_missing_v2_id_refusal_is_atomic_and_v1_export_stays_pending(self):
        refusal = self.report["negative_v2_missing_ids"]
        sentinel = EVIDENCE / refusal["sentinel_relative_path"]
        stderr = EVIDENCE / refusal["stderr_relative_path"]
        stdout = EVIDENCE / refusal["stdout_relative_path"]
        self.assertEqual(refusal["code"], "LineageUnavailable")
        self.assertNotEqual(refusal["exit_status"], 0)
        self.assertEqual(hashlib.sha256(sentinel.read_bytes()).hexdigest(), refusal["sentinel_sha256"])
        self.assertEqual(hashlib.sha256(stderr.read_bytes()).hexdigest(), refusal["stderr_sha256"])
        self.assertEqual(hashlib.sha256(stdout.read_bytes()).hexdigest(), refusal["stdout_sha256"])
        self.assertIn(b"LineageUnavailable", stdout.read_bytes() + stderr.read_bytes())
        self.assertIn("not tested", self.report["legacy_v1_design_export_refusal"])
        self.assertIn("V-rep build/audit only", self.report["tested_scope"])

    def test_control_volume_is_exact_rational(self):
        for result in self.report["cases"]:
            with self.subTest(case=result["id"]):
                numerator, denominator = map(int, result["vrep_volume_exact_mm3"].split("/"))
                self.assertGreater(Fraction(numerator, denominator), 0)
                self.assertEqual(result["vrep_status"], "valid")


if __name__ == "__main__":
    unittest.main()
