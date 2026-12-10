"""Synthetic gates for the frozen h1/h2/h3 q16 post-run comparators.

These tests build records from the frozen maps but perform no mechanics.
"""

from __future__ import annotations

import importlib.util
import json
import sys
import tempfile
import tracemalloc
import unittest
from pathlib import Path
from copy import deepcopy

ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / "scripts/benchmarking/gismo_fieldcraft/compare_hlevel_results.py"
spec = importlib.util.spec_from_file_location("sct_hlevel_comparator", SCRIPT)
assert spec is not None and spec.loader is not None
compare = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = compare
spec.loader.exec_module(compare)


def _records(level: int):
    data = compare._frozen_inputs(level)
    manifest, mapper = data["manifest"], data["mapper_entry"]
    ndof = manifest["space"]["scalar_ndof"]
    vector_dofs = 3 * ndof
    blocks = []
    for cell in manifest["cells"]:
        blocks.append({
            "id": cell["id"], "degrees": [2, 2, 2], "control_order": "u-major,v-major,w-fast",
            "controls": deepcopy(cell["controls_homogeneous"]),
            "dofs": deepcopy(cell["scalar_dofs"]),
        })
    support = manifest["frozen_boundary_sets"]["support_faces"]
    load = manifest["frozen_boundary_sets"]["load_faces"]
    audit_expected_key = "expected_analytic" if level == 3 else "expected"
    audit = data["boundary_entry"]["q16_surface_integral"][audit_expected_key]
    manifest_key = "h3_manifest" if level == 3 else f"h{level}_manifest"
    rust = {
        "schema": "solidcraft_mechanical_result_v1",
        "job": deepcopy(data["job"]) if level == 3 else {"schema": "solidcraft_mechanical_job_v1", "order": 16},
        "scalar_dofs": ndof, "analysis_blocks": blocks,
        "supports": [{"faces": [[x["patch"], x["side"]] for x in support], "components": [0, 1, 2]}],
        "loads": [{"faces": [[x["patch"], x["side"]] for x in load], "area_mm2": audit["area_mm2"]}],
        "displacement_mm_xyz": [1.0] * vector_dofs,
        "applied_resultant_n": deepcopy(audit["resultant_n"]),
        "applied_moment_n_mm": deepcopy(audit["moment_n_mm"]),
        "strain_energy_n_mm": 2.0, "external_work_n_mm": 4.0,
        "relative_residual": 0.0, "relative_force_balance": 0.0,
        "relative_moment_balance": 0.0, "relative_work_energy_error": 0.0,
    }
    scalar_map = manifest["implementation_maps"]["gismo_expected"]
    rows = []
    for patch, dofs in zip(scalar_map["patch_order"], scalar_map["local_to_global_scalar"], strict=True):
        rows.append({"patch": patch,
                     "local_to_global_interleaved_xyz": [3 * scalar + c for scalar in dofs for c in range(3)]})
    gismo = {
        "schema": "gismo_fieldcraft_elasticity_run_v1", "case": "x64_y64", "level": level,
        "quadrature_order_per_direction": 16, "status": "mechanics_solved", "solver_invoked": True,
        "scalar_dofs": ndof, "vector_dofs": vector_dofs,
        "input_hashes": {"source-manifest_json": compare.PINNED[manifest_key][1]},
        "geometry": {"patch_count": mapper["patch_count"], "interface_count": mapper["interface_count"],
                     "external_side_count": mapper["boundary_side_count"]},
        "mapping": {"actual_gismo_mapper_verified": True,
                    "canonical_c0_trace_pairs_checked": mapper["c0_component_pair_checks"] // 3,
                    "gismo_trace_pairs_equal_for_xyz": mapper["c0_component_pair_checks"]},
        "canonical_vector_maps_by_patch": rows,
        "gismo_to_canonical_vector_by_component": [
            [3 * int(scalar) + component for scalar in mapper["gismo_scalar_to_rust_canonical"].split(",")]
            for component in range(3)
        ],
        "boundary": {
            "load": {"identities_verified": True, "face_count": len(load), "faces": deepcopy(load), "area_mm2": audit["area_mm2"]},
            "support": {"identities_verified": True, "face_count": len(support), "faces": deepcopy(support)},
        },
        "canonical_displacement_xyz_interleaved": [1.0] * vector_dofs,
        "applied_resultant_n": deepcopy(audit["resultant_n"]),
        "applied_moment_n_mm": deepcopy(audit["moment_n_mm"]),
        "strain_energy_n_mm": 2.0, "compliance_n_mm": 4.0,
        "reduced_residual_ratio": 0.0, "force_balance_relative_error": 0.0,
        "moment_balance_relative_error": 0.0, "work_balance_relative_error": 0.0,
    }
    return rust, gismo


class HLevelComparisonTests(unittest.TestCase):
    def test_synthetic_positive_h1_h2(self):
        for level in (1, 2):
            with self.subTest(level=level):
                rust, gismo = _records(level)
                report = compare.compare_records(level, rust, gismo)
                self.assertEqual(report["status"], "passed", report["failures"])
                self.assertTrue(all(gate["passed"] for gate in report["gates"].values()))

    def test_energy_displacement_and_equilibrium_gates_fail(self):
        rust, gismo = _records(1)
        gismo["strain_energy_n_mm"] *= 1.01
        gismo["canonical_displacement_xyz_interleaved"][0] += 1.0
        gismo["reduced_residual_ratio"] = 1.0e-3
        report = compare.compare_records(1, rust, gismo)
        self.assertEqual(report["status"], "failed")
        self.assertFalse(report["gates"]["energy_agreement_relative"]["passed"])
        self.assertFalse(report["gates"]["displacement_coefficients_relative_l2"]["passed"])
        self.assertFalse(report["gates"]["gismo_reduced_residual"]["passed"])

    def test_mapper_corruption_is_refused(self):
        rust, gismo = _records(1)
        gismo["canonical_vector_maps_by_patch"][0]["local_to_global_interleaved_xyz"][0] += 1
        with self.assertRaises(compare.ComparisonError):
            compare.compare_records(1, rust, gismo)

    def test_boundary_identity_corruption_is_refused(self):
        rust, gismo = _records(2)
        gismo["boundary"]["load"]["faces"][0]["side"] = "v1"
        with self.assertRaises(compare.ComparisonError):
            compare.compare_records(2, rust, gismo)

    def test_synthetic_positive_h3(self):
        rust, gismo = _records(3)
        report = compare.compare_records(3, rust, gismo)
        self.assertEqual(report["status"], "passed", report["failures"])
        self.assertEqual(report["protocol_sha256"], compare.H3_PROTOCOL_SHA256)
        self.assertEqual(len(report["gates"]), 20)
        self.assertTrue(all(gate["passed"] for gate in report["gates"].values()))

    def test_h3_mapper_and_boundary_tampering_are_refused(self):
        rust, gismo = _records(3)
        gismo["canonical_vector_maps_by_patch"][0]["local_to_global_interleaved_xyz"][0] += 1
        with self.assertRaises(compare.ComparisonError):
            compare.compare_records(3, rust, gismo)
        rust, gismo = _records(3)
        gismo["boundary"]["support"]["faces"][0]["side"] = "v1"
        with self.assertRaises(compare.ComparisonError):
            compare.compare_records(3, rust, gismo)

    def test_h3_frozen_job_tamper_is_refused(self):
        pinned_path, expected_sha = compare.PINNED["h3_job"]
        with tempfile.TemporaryDirectory(prefix="h3-job-tamper-") as temp_name:
            altered = json.loads(pinned_path.read_text(encoding="utf-8"))
            altered["order"] = 32
            altered_path = Path(temp_name) / "tampered-job.json"
            altered_path.write_text(json.dumps(altered), encoding="utf-8")
            compare.PINNED["h3_job"] = (altered_path, expected_sha)
            try:
                with self.assertRaisesRegex(compare.ComparisonError, "frozen h3_job SHA-256"):
                    compare._frozen_inputs(3)
            finally:
                compare.PINNED["h3_job"] = (pinned_path, expected_sha)

    def test_large_irrelevant_matrix_is_skipped_during_stream_read(self):
        _, gismo = _records(3)
        with tempfile.TemporaryDirectory(prefix="h3-stream-gismo-") as temp_name:
            path = Path(temp_name) / "gismo-result.json"
            prefix = json.dumps(gismo, separators=(",", ":")).encode("utf-8")[:-1]
            with path.open("wb") as target:
                target.write(prefix)
                target.write(b',"canonical_full_stiffness":{"rows":[')
                group = b"[0,0,0]," * 8192
                for _ in range(122):
                    target.write(group)
                target.write(b"[0,0,0]]}}")

            tracemalloc.start()
            try:
                parsed = compare._read_gismo_comparison_fields(path)
                _, peak = tracemalloc.get_traced_memory()
            finally:
                tracemalloc.stop()
            self.assertNotIn("canonical_full_stiffness", parsed)
            self.assertEqual(parsed["level"], 3)
            self.assertEqual(len(parsed["canonical_displacement_xyz_interleaved"]), 3 * 45951)
            self.assertLess(peak, 128 * 1024 * 1024)

    def test_malformed_irrelevant_matrix_nesting_is_refused(self):
        _, gismo = _records(3)
        with tempfile.TemporaryDirectory(prefix="h3-malformed-gismo-") as temp_name:
            path = Path(temp_name) / "gismo-result.json"
            prefix = json.dumps(gismo, separators=(",", ":")).encode("utf-8")[:-1]
            path.write_bytes(prefix + b',"canonical_full_stiffness":{"entries":[[0,0,1]}]}}')
            with self.assertRaisesRegex(compare.ComparisonError, "mismatched JSON container"):
                compare._read_gismo_comparison_fields(path)

if __name__ == "__main__":
    unittest.main()
