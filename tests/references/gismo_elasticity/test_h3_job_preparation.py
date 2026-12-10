from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / "scripts/benchmarking/gismo_fieldcraft/prepare_h3_job.py"
SPEC = importlib.util.spec_from_file_location("prepare_h3_job", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
prepare_h3_job = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(prepare_h3_job)

BASE = ROOT / "tests/references/gismo_elasticity"


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


class H3JobPreparationTests(unittest.TestCase):
    def setUp(self) -> None:
        self.source_job = read_json(BASE / "mechanical_jobs/fieldcraft_x64_y64_h2_q16.json")
        self.model = read_json(ROOT / "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json")
        self.audit = read_json(BASE / "boundary_load_audit.json")
        self.generated = prepare_h3_job.build_h3_job(self.source_job, self.model, self.audit)

    def test_committed_job_is_exactly_reproducible_without_solver(self) -> None:
        committed = BASE / "mechanical_jobs/fieldcraft_x64_y64_h3_q16.json"
        expected = prepare_h3_job.canonical_bytes(self.generated)
        actual = committed.read_bytes()
        self.assertEqual(actual, expected)
        self.assertEqual(
            hashlib.sha256(actual).hexdigest(),
            "fc4ddcd2615028616caa73494fca547f509d96d2845047d644071e6aa62bdf0e",
        )

    def test_full_uniform_octree_refinement_counts(self) -> None:
        plan = self.generated["plan"]
        self.assertEqual(plan["max_depth"], 3)
        self.assertEqual(plan["max_cells"], 10240)
        self.assertEqual([len(step["refine"]) for step in plan["steps"]], [10, 80, 640])
        leaves = 10 * 8**3
        self.assertEqual(leaves, 5120)
        for stage, width in zip(plan["steps"], (1, 2, 4), strict=True):
            rows = stage["refine"]
            roots = {row["root"] for row in rows}
            self.assertEqual(len(roots), 10)
            self.assertEqual(len({prepare_h3_job._leaf_key(row) for row in rows}), 10 * width**3)

    def test_fixed_physics_and_design_face_selection(self) -> None:
        self.assertEqual(self.generated["order"], 16)
        self.assertEqual(self.generated["material"], {"young_mpa": 210000.0, "poisson": 0.3})
        self.assertEqual(self.generated["supports"][0]["select"], {
            "feature": "outer/profile", "plane": {"axis": 1, "coordinate_mm": 0}
        })
        self.assertEqual(self.generated["supports"][0]["components"], [0, 1, 2])
        self.assertEqual(self.generated["loads"][0]["select"], {
            "feature": "outer/profile", "plane": {"axis": 1, "coordinate_mm": 50}
        })
        self.assertEqual(self.generated["loads"][0]["vector_mpa"], [6.25, 0, 0])
        audited = self.audit["entries"]["x64_y64_h2"]
        self.assertEqual(audited["support"]["face_count"], 80)
        self.assertEqual(audited["load"]["face_count"], 16)
        self.assertEqual(len({(row["patch"].split("/")[0], row["side"])
                              for row in audited["support"]["faces"]}), 5)
        self.assertEqual(len({(row["patch"].split("/")[0], row["side"])
                              for row in audited["load"]["faces"]}), 1)
        self.assertEqual(audited["q16_surface_integral"]["expected"]["area_mm2"], 320.0)
        self.assertEqual(audited["q16_surface_integral"]["expected"]["resultant_n"], [2000.0, 0.0, 0.0])

    def test_rejects_non_q16_or_wrong_face_selector_atomically(self) -> None:
        altered = copy.deepcopy(self.source_job)
        altered["order"] = 24
        with self.assertRaises(prepare_h3_job.JobPreparationError):
            prepare_h3_job.build_h3_job(altered, self.model, self.audit)
        altered = copy.deepcopy(self.source_job)
        altered["supports"][0]["select"]["feature"] = "outer/outline"
        with self.assertRaises(prepare_h3_job.JobPreparationError):
            prepare_h3_job.build_h3_job(altered, self.model, self.audit)


if __name__ == "__main__":
    unittest.main()
