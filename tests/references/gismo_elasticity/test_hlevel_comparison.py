"""Synthetic gates for the frozen h1/h2 q16 post-run comparator.

These tests build records from the frozen maps but perform no mechanics.
"""

from __future__ import annotations

import importlib.util
import sys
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
    audit = data["boundary_entry"]["q16_surface_integral"]["expected"]
    rust = {
        "schema": "solidcraft_mechanical_result_v1",
        "job": {"schema": "solidcraft_mechanical_job_v1", "order": 16},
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
        "input_hashes": {"source-manifest_json": compare.PINNED[f"h{level}_manifest"][1]},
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


if __name__ == "__main__":
    unittest.main()
