#!/usr/bin/env python3
"""Focused checks for the independent curved-profile lineage oracle."""
import copy
import json
import os
import unittest
from pathlib import Path

import nurbs_profile_lineage_oracle as oracle


DEFAULT_RECIPE = Path(__file__).with_name("nurbs_profile_lineage_v2.recipe.json")
DEFAULT_MODEL = Path(__file__).resolve().parents[2] / "build/nurbs-profile-v2.json"
RECIPE_PATH = Path(os.environ.get("NURBS_PROFILE_RECIPE", DEFAULT_RECIPE))
MODEL_PATH = Path(os.environ.get("NURBS_PROFILE_MODEL", DEFAULT_MODEL))


class NurbsProfileLineageOracleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not RECIPE_PATH.is_file():
            raise unittest.SkipTest(f"source recipe unavailable: {RECIPE_PATH}")
        cls.recipe = json.loads(RECIPE_PATH.read_text())

    def test_source_circle_has_exact_closed_fraction_spans(self):
        report = oracle.validate_source(self.recipe)
        self.assertEqual(report["source_id"], "source-circle-curve")
        self.assertTrue(report["closed_source"])
        self.assertEqual([row["interval"] for row in report["source_spans"]],
                         [["0", "1"], ["1", "3"], ["3", "7"], ["7", "10"]])
        self.assertEqual(report["cox_de_boor_source_checks"], 24)

    @unittest.skipUnless(MODEL_PATH.is_file(), "native curved-profile model not supplied")
    def test_real_model_lateral_faces_match_original_nurbs_and_have_complete_lineage(self):
        model = json.loads(MODEL_PATH.read_text())
        result = oracle.check_model(self.recipe, model)
        self.assertEqual(result["lateral_source_face_count"], 8)
        self.assertEqual(result["source_entity_id"], "source-circle-curve")
        self.assertEqual(result["exact_fraction_tensor_vs_cox_checks"], 192)
        self.assertEqual(result["reversed_face_count"], 0)
        for parts in result["source_span_coverage"].values():
            self.assertEqual(len(parts), 2)

    @unittest.skipUnless(MODEL_PATH.is_file(), "native curved-profile model not supplied")
    def test_oracle_rejects_a_mutated_entity_id_or_orientation(self):
        model = json.loads(MODEL_PATH.read_text())
        face = next(f for f in model["design_faces"] if f.get("source_domain"))
        bad_entity = copy.deepcopy(model)
        bad_face = next(f for f in bad_entity["design_faces"] if f.get("source_domain"))
        bad_face["lineage"]["sketch_entity_id"] = "invented-identity"
        with self.assertRaisesRegex(AssertionError, "entity identity"):
            oracle.check_model(self.recipe, bad_entity)
        bad_orientation = copy.deepcopy(model)
        bad_face = next(f for f in bad_orientation["design_faces"] if f.get("source_domain"))
        bad_face["source_domain"]["orientation_reversed"] = True
        with self.assertRaisesRegex(AssertionError, "orientation flag"):
            oracle.check_model(self.recipe, bad_orientation)


if __name__ == "__main__":
    unittest.main()
