"""Independent recipe-derived polygon design-topology expectations."""

import copy
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "references"))
from design_brep_polygon_oracle import MANIFEST, analyze_recipe, build_report  # noqa: E402


class PolygonDesignTopologyOracleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.manifest = json.loads(MANIFEST.read_text())

    def test_frozen_v2_counts_metrics_and_lineage(self):
        for case in self.manifest["v2_cases"]:
            with self.subTest(case=case["id"]):
                actual = analyze_recipe(case["recipe"])
                expected = case["expected"]
                for key in ("faces", "edges", "vertices", "inner_loops", "shells", "genus"):
                    self.assertEqual(actual["counts"][key], expected[key], key)
                self.assertEqual(actual["volume_mm3"], expected["volume_mm3"])
                self.assertEqual(actual["surface_area_mm2"], expected["surface_area_mm2"])
                self.assertEqual(
                    actual["euler_check"]["left"], actual["euler_check"]["right"]
                )
                ids = {item["sketch_entity_id"] for item in actual["lineage_faces"] if item["sketch_entity_id"]}
                recipe_ids = set(case["recipe"]["outer"]["entity_ids"])
                for op in case["recipe"]["operations"]:
                    recipe_ids.update(op["entity_ids"])
                self.assertEqual(ids, recipe_ids)
                self.assertEqual(len(actual["lineage_faces"]), actual["counts"]["faces"])

    def test_edge_groups_match_each_explicit_source_entity(self):
        for case in self.manifest["v2_cases"]:
            with self.subTest(case=case["id"]):
                actual = analyze_recipe(case["recipe"])
                groups = actual["edge_length_groups"]
                expected_keys = set()
                recipe = case["recipe"]
                for loop in [recipe["outer"]]:
                    for entity_id in loop["entity_ids"]:
                        expected_keys.update((f"outer_boundary:{entity_id}", f"longitudinal:{entity_id}"))
                for op in recipe["operations"]:
                    kind = "through" if op["z_interval_mm"] == [0, recipe["height_mm"]] else "blind"
                    group = "through_boundary" if kind == "through" else "pocket_opening"
                    for entity_id in op["entity_ids"]:
                        expected_keys.update((f"{group}:{entity_id}", f"longitudinal:{entity_id}"))
                        if kind == "blind":
                            expected_keys.add(f"pocket_floor:{entity_id}")
                self.assertEqual(set(groups), expected_keys)
                actual_histogram = {}
                for row in groups.values():
                    actual_histogram[row["length_mm"]] = actual_histogram.get(row["length_mm"], 0) + row["count"]
                expected_histogram = {}
                for row in case["expected"]["edge_length_groups_mm"].values():
                    length = row["length"]
                    expected_histogram[length] = expected_histogram.get(length, 0) + row["count"]
                self.assertEqual(actual_histogram, expected_histogram)

    def test_lineage_roles_follow_only_explicit_operation_and_entity_ids(self):
        for case in self.manifest["v2_cases"]:
            with self.subTest(case=case["id"]):
                recipe = case["recipe"]
                expected = [
                    {"operation_id": recipe["base_operation_id"], "role": role, "sketch_entity_id": None}
                    for role in ("cap_start", "cap_end")
                ]
                expected.extend(
                    {"operation_id": recipe["base_operation_id"], "role": "lateral", "sketch_entity_id": entity}
                    for entity in recipe["outer"]["entity_ids"]
                )
                for op in recipe["operations"]:
                    through = op["z_interval_mm"] == [0, recipe["height_mm"]]
                    role = "through_wall" if through else "pocket_wall"
                    expected.extend(
                        {"operation_id": op["operation_id"], "role": role, "sketch_entity_id": entity}
                        for entity in op["entity_ids"]
                    )
                    if not through:
                        expected.append({"operation_id": op["operation_id"], "role": "pocket_floor", "sketch_entity_id": None})
                self.assertEqual(analyze_recipe(recipe)["lineage_faces"], sorted(expected, key=lambda x: (x["operation_id"], x["role"], x["sketch_entity_id"] or "")))

    def test_missing_or_duplicate_entity_ids_are_refused(self):
        for case in self.manifest["v2_cases"]:
            bad_missing = copy.deepcopy(case["recipe"])
            bad_missing["outer"].pop("entity_ids")
            with self.subTest(case=case["id"], defect="missing"):
                with self.assertRaises(ValueError):
                    analyze_recipe(bad_missing)
        bad_duplicate = copy.deepcopy(self.manifest["v2_cases"][0]["recipe"])
        bad_duplicate["outer"]["entity_ids"][-1] = bad_duplicate["outer"]["entity_ids"][0]
        with self.assertRaises(ValueError):
            analyze_recipe(bad_duplicate)

    @staticmethod
    def _entity_segments(recipe):
        segments = {}
        for loop in [recipe["outer"], *recipe["operations"]]:
            vertices, entity_ids = loop["vertices"], loop["entity_ids"]
            for index, entity_id in enumerate(entity_ids):
                endpoints = tuple(sorted((tuple(vertices[index]), tuple(vertices[(index + 1) % len(vertices)]))))
                segments[entity_id] = endpoints
        return segments

    def test_loop_reindexing_preserves_source_entity_identity(self):
        for case in self.manifest["v2_cases"]:
            with self.subTest(case=case["id"]):
                original = analyze_recipe(case["recipe"])
                rotated = copy.deepcopy(case["recipe"])
                for loop in [rotated["outer"], *rotated["operations"]]:
                    k = 1
                    loop["vertices"] = loop["vertices"][k:] + loop["vertices"][:k]
                    loop["entity_ids"] = loop["entity_ids"][k:] + loop["entity_ids"][:k]
                reversed_recipe = copy.deepcopy(case["recipe"])
                for loop in [reversed_recipe["outer"], *reversed_recipe["operations"]]:
                    vertices, entity_ids = loop["vertices"], loop["entity_ids"]
                    loop["vertices"] = [vertices[0], *reversed(vertices[1:])]
                    loop["entity_ids"] = list(reversed(entity_ids))
                source_segments = self._entity_segments(case["recipe"])
                for variant in (rotated, reversed_recipe):
                    changed = analyze_recipe(variant)
                    self.assertEqual(self._entity_segments(variant), source_segments)
                    self.assertEqual(changed["counts"], original["counts"])
                    self.assertEqual(changed["volume_mm3"], original["volume_mm3"])
                    self.assertEqual(changed["surface_area_mm2"], original["surface_area_mm2"])
                    self.assertEqual(changed["lineage_faces"], original["lineage_faces"])

    def test_legacy_corpora_are_refused_for_semantic_lineage(self):
        report = build_report()
        self.assertEqual(sum(row["cases"] for row in report["legacy_coverage"]), 111)
        self.assertTrue(all(row["design_export_status"] == "LineageUnavailable" for row in report["legacy_coverage"]))
        self.assertEqual(report["host_schema"], "unresolved; no host behavior inferred by this oracle")

    def test_expected_report_is_reproducible(self):
        actual = json.dumps(build_report(), indent=2, sort_keys=True) + "\n"
        frozen = (ROOT / "tests/solidcraft_direct_records/polygon_topology_expected.json").read_text()
        self.assertEqual(actual, frozen)


if __name__ == "__main__":
    unittest.main()
