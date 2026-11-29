"""Freeze the black-box CLI inputs and assertions before kernel measurement."""

import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PLAN = ROOT / "tests/solidcraft_direct_records/v2_cli_validation_plan.json"
MANIFEST = ROOT / "tests/solidcraft_direct_records/polygon_topology_manifest.json"
EXPECTED = ROOT / "tests/solidcraft_direct_records/polygon_topology_expected.json"


class V2CliValidationPlanTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plan = json.loads(PLAN.read_text())
        cls.manifest = json.loads(MANIFEST.read_text())
        cls.expected = json.loads(EXPECTED.read_text())

    def test_frozen_recipe_hashes_and_expected_lineage_match_sources(self):
        expected_by_id = {row["id"]: row for row in self.expected["v2_positive_cases"]}
        self.assertEqual(len(self.plan["positive_cases"]), len(self.manifest["v2_cases"]))
        for plan_case, source_case in zip(self.plan["positive_cases"], self.manifest["v2_cases"]):
            self.assertEqual(plan_case["id"], source_case["id"])
            self.assertEqual(plan_case["recipe"], source_case["recipe"])
            canonical = json.dumps(plan_case["recipe"], sort_keys=True, separators=(",", ":")).encode()
            self.assertEqual(hashlib.sha256(canonical).hexdigest(), plan_case["recipe_sha256_canonical_json"])
            expected_lineage = expected_by_id[plan_case["id"]]["lineage_faces"]
            self.assertEqual(plan_case["expected_vrep_patch_lineage_keys"], expected_lineage)
            self.assertEqual(plan_case["expected_design_brep"]["lineage_faces"], expected_lineage)
            self.assertEqual(plan_case["expected_vrep_volume_mm3"], expected_by_id[plan_case["id"]]["volume_mm3"])
            self.assertTrue(all("sketch_entity_id" in row for row in expected_lineage))
            self.assertTrue(all("entity_id" not in row for row in expected_lineage))

    def test_refusal_corpus_is_frozen_and_command_status_is_pending(self):
        total = sum(row["cases"] for row in self.manifest["legacy_corpora"])
        self.assertEqual(total, self.plan["legacy_refusal_corpus"]["total_cases"])
        self.assertEqual(total, 111)
        self.assertTrue(all(row["expected_code"] == "LineageUnavailable" for row in self.plan["legacy_refusal_corpus"]["sources"]))
        self.assertIn("PENDING", self.plan["command_contract"]["legacy_design_refusal"])
        self.assertIn("qualifies only the audited V-rep", self.plan["command_contract"]["vrep_audit"])
        self.assertIn("PENDING", self.plan["command_contract"]["design_brep_export"])
        self.assertTrue(self.plan["vrep_build_audit_assertions"])
        self.assertTrue(self.plan["pending_design_brep_export_assertions"])
        self.assertFalse(any("design-B-rep export" in line and "vrep_audit" in line for line in self.plan["vrep_build_audit_assertions"]))


if __name__ == "__main__":
    unittest.main()
