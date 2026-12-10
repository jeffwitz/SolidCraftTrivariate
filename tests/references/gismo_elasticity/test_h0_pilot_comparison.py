"""Synthetic format and gate checks for the post-run h0 comparator.

No FieldCraft mechanical assembly or solve is performed here.
"""

from __future__ import annotations

import importlib.util
import json
import re
import sys
import tempfile
import unittest
from argparse import Namespace
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.sparse import eye


ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / "scripts/benchmarking/gismo_fieldcraft/compare_h0_pilot.py"
spec = importlib.util.spec_from_file_location("sct_h0_comparator", SCRIPT)
assert spec is not None and spec.loader is not None
compare = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = compare
spec.loader.exec_module(compare)
import h0_pilot_provenance as provenance  # noqa: E402
import h0_pilot_cli as pilot_cli  # noqa: E402
import run_scipy_h0_reference as gate_runner  # noqa: E402


def _controls() -> list[list[float]]:
    values = []
    for i in range(3):
        for j in range(3):
            for k in range(3):
                values.append([i, j, k, 2])
    return values


def _manifest() -> dict:
    patch_order = [f"p{i}" for i in range(10)]
    local_maps = [list(range(27))]
    next_id = 27
    for _ in range(1, 9):
        local_maps.append(list(range(9)) + list(range(next_id, next_id + 18)))
        next_id += 18
    local_maps.append(list(range(27)))
    assert next_id == 171
    cells = [
        {"id": name, "controls_homogeneous": _controls(), "scalar_dofs": mapping}
        for name, mapping in zip(patch_order, local_maps, strict=True)
    ]
    support = [{"patch": "p0", "side": "u0"}]
    load = [{"patch": "p0", "side": "v1"}]
    return {
        "schema": "synthetic_rational_q2_c0_manifest_v1",
        "case": "x64_y64",
        "space": {"level": 0, "scalar_ndof": 171},
        "cells": cells,
        "implementation_maps": {
            "rust": {
                "scalar_ndof": 171,
                "patch_order": patch_order,
                "local_to_global_scalar": local_maps,
            },
            "gismo_expected": {"scalar_ndof": 171, "patch_order": patch_order, "local_to_global_scalar": local_maps},
        },
        "frozen_boundary_sets": {"support_faces": support, "load_faces": load},
    }


def _sparse_csr(matrix) -> dict:
    csr = matrix.tocsr()
    return {
        "format": "csr_zero_based",
        "row_count": csr.shape[0],
        "column_count": csr.shape[1],
        "nnz": csr.nnz,
        "indptr": csr.indptr.tolist(),
        "indices": csr.indices.tolist(),
        "values": csr.data.tolist(),
    }


def _scipy_record(q, digest, matrix, force, displacement, fixed, free):
    n_vector = len(force)
    return {
        "schema": "fieldcraft_scipy_h0_reference_v1", "case": "x64_y64", "level": 0,
        "quadrature_order": q, "manifest_sha256": digest, "manifest_index_sha256": digest,
        "scalar_dof_count": 171, "vector_dof_count": n_vector, "matrix": _sparse_csr(matrix),
        "rhs_interleaved_xyz": force.tolist(), "displacement_interleaved_xyz": displacement.tolist(),
        "fixed_vector_dofs": fixed.tolist(), "free_vector_dofs": free.tolist(),
        "reaction_interleaved_xyz": np.zeros(n_vector).tolist(),
        "support_reaction_interleaved_xyz": np.zeros(n_vector).tolist(),
        "reaction_resultant_n_xyz": [0.0, 0.0, 0.0], "reaction_moment_n_mm_xyz": [0.0, 0.0, 0.0],
        "loaded_area_mm2": 1.0, "applied_resultant_n_xyz": [0.0, 0.0, 0.0],
        "applied_moment_n_mm_xyz": [0.0, 0.0, 0.0], "strain_energy_n_mm": 1.0,
        "external_work_n_mm": 2.0, "solver_residual_ratio": 0.0,
        "independent_reduced_residual_ratio": 0.0, "matrix_symmetry_ratio": 0.0,
        "mechanics_solved": True,
    }


def _rust_assembly_record(q, digest, force):
    n_scalar = 171
    return {
        "schema": "rust_gismo_fieldcraft_h0_assembly_v1", "case": "x64_y64", "level": 0,
        "quadrature_order": q, "source_manifest_sha256": digest, "scalar_dof_count": n_scalar,
        "patch_count": 10, "vector_dof_count": len(force), "stiffness_format": "block_csr_3x3",
        "stiffness_block_size": 3, "stiffness_index_semantics": "scalar_dof_block",
        "stiffness_index_base": 0, "stiffness_block_value_order": "row_major",
        "matrix_offsets": list(range(n_scalar + 1)), "matrix_columns": list(range(n_scalar)),
        "matrix_block_values_row_major": [
            [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0] for _ in range(n_scalar)
        ],
        "rhs_interleaved_xyz": force.tolist(), "support_faces": [], "loaded_area_mm2": 1.0,
        "applied_resultant_n_xyz": [0.0, 0.0, 0.0], "applied_moment_n_mm_xyz": [0.0, 0.0, 0.0],
        "mechanics_solved": False,
    }


def _rust_solve_record(q, force, displacement, fixed, free, patch_order, local_maps):
    n_scalar = 171
    blocks = [
        {"id": name, "degrees": [2, 2, 2], "control_order": "u-major,v-major,w-fast",
         "controls": _controls(), "dofs": mapping}
        for name, mapping in zip(patch_order, local_maps, strict=True)
    ]
    return {
        "schema": "solidcraft_mechanical_result_v1", "job": {"schema": "solidcraft_mechanical_job_v1", "order": q},
        "scalar_dofs": n_scalar, "analysis_blocks": blocks,
        "supports": [{"faces": [["p0", "u0"]], "components": [0, 1, 2]}],
        "loads": [{"faces": [["p0", "v1"]], "area_mm2": 1.0,
                   "resultant_n": [0.0, 0.0, 0.0], "moment_n_mm": [0.0, 0.0, 0.0]}],
        "force_n_xyz": force.tolist(), "displacement_mm_xyz": displacement.tolist(),
        "applied_resultant_n": [0.0, 0.0, 0.0], "applied_moment_n_mm": [0.0, 0.0, 0.0],
        "support_reaction_n": [0.0, 0.0, 0.0], "support_moment_n_mm": [0.0, 0.0, 0.0],
        "relative_force_balance": 0.0, "relative_moment_balance": 0.0, "volume_mm3": 1.0,
        "strain_energy_n_mm": 1.0, "external_work_n_mm": 2.0, "iterations": 2, "relative_residual": 0.0,
    }


def _gismo_record(q, force, fixed, free, patch_order, local_maps):
    n_vector = len(force)
    reduced_force = np.zeros(n_vector)
    reduced_force[free] = force[free]
    return {
        "schema": "gismo_fieldcraft_elasticity_run_v1", "case": "x64_y64", "level": 0,
        "quadrature_order_per_direction": q, "input_hashes": {"source_manifest_json": "a" * 64},
        "status": "mechanics_solved", "solver_invoked": True,
        "solver": "gsSparseSolver<>::CGDiagonal", "solver_tolerance": 1.0e-10,
        "solver_max_iterations": 20000, "cg_iterations": 2, "cg_reported_error": 0.0,
        "reduced_residual_ratio": 0.0, "scalar_dofs": 171, "vector_dofs": n_vector,
        "canonical_full_stiffness": {
            "shape": [n_vector, n_vector], "index_space": "Rust canonical interleaved vector DOFs",
            "storage": "coordinate triples [row,column,value]", "nonzeros": n_vector,
            "entries": [[i, i, 1.0] for i in range(n_vector)],
        },
        "canonical_full_force": force.tolist(), "canonical_displacement_xyz_interleaved": force.tolist(),
        "canonical_full_residual": np.zeros(n_vector).tolist(), "canonical_fixed_ids": fixed.tolist(),
        "canonical_free_ids": free.tolist(),
        "canonical_vector_maps_by_patch": [
            {"patch": name, "local_to_global_interleaved_xyz": [3 * scalar + c for scalar in mapping for c in range(3)]}
            for name, mapping in zip(patch_order, local_maps, strict=True)
        ],
        "canonical_fixed_reactions": [{"canonical_vector_id": int(dof), "reaction_n": 0.0} for dof in fixed],
        "canonical_reduced_force": reduced_force.tolist(), "reduced_force_vs_full_free_max_abs_difference": 0.0,
        "support_reaction_resultant_n": [0.0, 0.0, 0.0], "applied_resultant_n": [0.0, 0.0, 0.0],
        "strain_energy_n_mm": 1.0, "compliance_n_mm": 2.0,
        "work_balance_relative_error": 0.0, "force_balance_relative_error": 0.0,
        "boundary": {
            "load": {"face_count": 1, "identities_verified": True, "faces": [{"patch": "p0", "side": "v1"}]},
            "support": {"face_count": 1, "identities_verified": True, "faces": [{"patch": "p0", "side": "u0"}]},
        },
    }


def _records(manifest: dict) -> dict:
    n_vector = 3 * 171
    matrix = eye(n_vector, format="csr", dtype=float)
    force = np.zeros(n_vector)
    force[3 * 9], force[3 * 27] = 1.0, -1.0
    fixed = np.arange(27, dtype=np.int64)
    free = np.setdiff1d(np.arange(n_vector, dtype=np.int64), fixed)
    patch_order = manifest["implementation_maps"]["rust"]["patch_order"]
    local_maps = manifest["implementation_maps"]["rust"]["local_to_global_scalar"]
    records = {name: {} for name in ("scipy", "rust_assembly", "rust_solve", "gismo")}
    for q in (16, 32):
        records["scipy"][q] = _scipy_record(q, "a" * 64, matrix, force, force.copy(), fixed, free)
        records["rust_assembly"][q] = _rust_assembly_record(q, "a" * 64, force)
        records["rust_solve"][q] = _rust_solve_record(q, force, force.copy(), fixed, free, patch_order, local_maps)
        records["gismo"][q] = _gismo_record(q, force, fixed, free, patch_order, local_maps)
    return records


class FrozenH0ComparatorTests(unittest.TestCase):
    def setUp(self) -> None:
        self.manifest = _manifest()
        self.records = _records(self.manifest)

    def test_synthetic_cross_engine_records_pass_all_pilot_comparison_gates(self) -> None:
        physical_l2 = compare._physical_l2_error
        with patch.object(
            compare,
            "_physical_l2_error",
            side_effect=lambda manifest, candidate, reference, order=32: physical_l2(
                manifest, candidate, reference, order=2
            ),
        ):
            report = compare.compare_pilot(self.manifest, "a" * 64, self.records, enforce_fieldcraft=False)
        self.assertEqual(report["status"], "passed", report["failures"])
        self.assertTrue(report["gates"])
        self.assertTrue(all(gate["passed"] for gate in report["gates"].values()))
        self.assertEqual(report["runs"]["rust_solve"]["q16"]["energy_n_mm"], 1.0)

    def test_rust_assembly_applied_moment_uses_force_without_solved_run_metrics(self) -> None:
        coords = compare._coordinates(self.manifest)
        force = np.zeros(3 * len(coords))
        node = next(index for index, point in enumerate(coords) if all(value == 0 for value in point))
        force[3 * node] = 2000.0
        run = compare.Run(
            "rust_assembly", 16, eye(len(force), format="csr"), force,
            np.zeros_like(force), {}, np.array([], dtype=np.int64), np.arange(len(force)),
        )

        expected = [0.0, 0.0, 0.0]
        records = {
            "scipy": {16: {"loaded_area_mm2": 320.0, "applied_resultant_n_xyz": [2000.0, 0.0, 0.0],
                           "applied_moment_n_mm_xyz": expected}},
            "rust_assembly": {16: {"loaded_area_mm2": 320.0, "applied_resultant_n_xyz": [2000.0, 0.0, 0.0],
                                   "applied_moment_n_mm_xyz": expected}},
            "rust_solve": {16: {"applied_resultant_n": [2000.0, 0.0, 0.0], "applied_moment_n_mm": expected}},
            "gismo": {16: {
                "applied_resultant_n": [2000.0, 0.0, 0.0], "boundary": {
                    "load": {"face_count": 1, "identities_verified": True, "faces": [{"patch": "p0", "side": "v1"}]},
                    "support": {"face_count": 1, "identities_verified": True, "faces": [{"patch": "p0", "side": "u0"}]},
                },
            }},
        }
        surface = {"area_mm2": 320.0, "resultant_n": [2000.0, 0.0, 0.0], "moment_n_mm": expected}
        audit = {"entries": {"x64_y64_h0": {
            "manifest_sha256": "a" * 64,
            "q16_surface_integral": {"all_relative_errors_le_1e-10": True,
                                     "gismo_geometry": surface, "scipy_independent": surface},
        }}}
        runs = {"rust_assembly": {16: run}}
        report = {"manifest_sha256": "a" * 64, "runs": {
            engine: {"q16": {"applied_moment_n_mm_xyz": expected}}
            for engine in ("scipy", "rust_solve", "gismo")
        }, "gates": {}, "failures": []}

        compare._compare_load_and_boundary_gates(report, self.manifest, records, runs, coords, audit, True)
        self.assertTrue(report["gates"]["rust_assembly_q16_reported_applied_moment"]["passed"])

        records["rust_assembly"][16]["applied_moment_n_mm_xyz"] = [1.0, 0.0, 0.0]
        refused = {**report, "gates": {}, "failures": []}
        compare._compare_load_and_boundary_gates(refused, self.manifest, records, runs, coords, audit, True)
        self.assertFalse(refused["gates"]["rust_assembly_q16_reported_applied_moment"]["passed"])

    def test_missing_rust_solver_field_refuses_instead_of_skipping_a_gate(self) -> None:
        del self.records["rust_solve"][16]["analysis_blocks"]
        with self.assertRaisesRegex(compare.ComparisonError, "analysis_blocks"):
            compare.compare_pilot(self.manifest, "a" * 64, self.records, enforce_fieldcraft=False)

    def test_rust_support_resultant_must_match_fixed_dof_residual_sum(self) -> None:
        self.records["rust_solve"][16]["support_reaction_n"] = [1.0, 0.0, 0.0]
        with self.assertRaisesRegex(compare.ComparisonError, "support resultant differs"):
            compare.compare_pilot(self.manifest, "a" * 64, self.records, enforce_fieldcraft=False)

    def test_gismo_reduced_force_must_be_zero_on_fixed_canonical_dofs(self) -> None:
        self.records["gismo"][16]["canonical_reduced_force"][0] = 1.0
        with self.assertRaisesRegex(compare.ComparisonError, "nonzero on fixed canonical DOFs"):
            compare.compare_pilot(self.manifest, "a" * 64, self.records, enforce_fieldcraft=False)

    def test_rust_solve_controls_must_match_manifest_projectively(self) -> None:
        self.records["rust_solve"][16]["analysis_blocks"][0]["controls"][1][0] += 1
        with self.assertRaisesRegex(compare.ComparisonError, "homogeneous controls disagree"):
            compare.compare_pilot(self.manifest, "a" * 64, self.records, enforce_fieldcraft=False)

    def test_wrong_gismo_sparse_schema_refuses(self) -> None:
        self.records["gismo"][32]["canonical_full_stiffness"]["storage"] = "dense"
        with self.assertRaisesRegex(compare.ComparisonError, "format/dimensions"):
            compare.compare_pilot(self.manifest, "a" * 64, self.records, enforce_fieldcraft=False)

    def test_q32_reported_energy_is_checked_against_its_matrix(self) -> None:
        self.records["gismo"][32]["strain_energy_n_mm"] = 1.01
        physical_l2 = compare._physical_l2_error
        with patch.object(compare, "_physical_l2_error", side_effect=lambda manifest, candidate, reference, order=32: physical_l2(manifest, candidate, reference, order=2)):
            report = compare.compare_pilot(self.manifest, "a" * 64, self.records, enforce_fieldcraft=False)
        self.assertFalse(report["gates"]["gismo_q32_reported_energy_vs_matrix"]["passed"])

    def test_rust_gismo_q16_energy_has_a_direct_cross_gate(self) -> None:
        self.records["gismo"][16]["canonical_full_stiffness"]["entries"][27][2] = 1.001
        self.records["gismo"][16]["canonical_full_residual"][27] = 0.001
        physical_l2 = compare._physical_l2_error
        with patch.object(compare, "_physical_l2_error", side_effect=lambda manifest, candidate, reference, order=32: physical_l2(manifest, candidate, reference, order=2)):
            report = compare.compare_pilot(self.manifest, "a" * 64, self.records, enforce_fieldcraft=False)
        self.assertFalse(report["gates"]["rust_gismo_q16_energy_cross_defect"]["passed"])

    def test_fieldcraft_mode_requires_independent_boundary_load_audit(self) -> None:
        physical_l2 = compare._physical_l2_error
        with patch.object(
            compare, "_physical_l2_error",
            side_effect=lambda manifest, candidate, reference, order=32: physical_l2(
                manifest, candidate, reference, order=2
            ),
        ):
            with self.assertRaisesRegex(compare.ComparisonError, "boundary_load_audit is required"):
                compare.compare_pilot(self.manifest, "a" * 64, self.records, enforce_fieldcraft=True)

    def test_production_cli_passes_boundary_audit_to_the_frozen_gate(self) -> None:
        args = Namespace(
            authorization_record=Path("auth.json"), pre_run_gate=Path("gate.json"),
            campaign_environment=Path("environment.json"), pilot_sequence=Path("sequence.md"),
            manifest=Path("manifest.json"), index=Path("index.json"),
            boundary_load_audit=Path("boundary.json"),
            rust_receipt_q16=Path("rust16.json"), rust_receipt_q32=Path("rust32.json"),
        )
        paths = {engine: {q: Path(f"{engine}-{q}.json") for q in (16, 32)}
                 for engine in ("scipy", "rust_assembly", "rust_solve", "gismo")}
        seen: dict[str, object] = {}

        def compare_cli_call(manifest, digest, records, **kwargs):
            seen.update(kwargs)
            raise compare.ComparisonError("boundary_load_audit is required for the frozen FieldCraft area/moment gate")

        with patch.object(pilot_cli, "validate_provenance", return_value={}), \
             patch.object(compare, "_read_json", return_value=None), \
             patch.object(compare, "sha256", return_value="a" * 64), \
             patch.object(compare, "compare_pilot", side_effect=compare_cli_call):
            with self.assertRaisesRegex(compare.ComparisonError, "boundary_load_audit is required"):
                pilot_cli._verify_and_compare(args, compare, self.manifest, self.records, paths)
        self.assertIn("boundary_audit", seen)
        self.assertIsNone(seen["boundary_audit"])

    def test_cli_writes_a_refusal_report_when_a_frozen_gate_fails(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "comparison.json"
            argv = ["--output", str(output)]
            for role in ("scipy", "rust-assembly", "rust-solve", "gismo"):
                for order in (16, 32):
                    argv.extend([f"--{role}-q{order}", f"{role}-{order}.json"])
            for order in (16, 32):
                argv.extend([f"--rust-receipt-q{order}", f"rust-receipt-{order}.json"])
            with patch.object(pilot_cli, "_load_outputs", return_value=(self.records, {}, {})), \
                 patch.object(pilot_cli, "_verify_and_compare", side_effect=compare.ComparisonError("boundary audit missing")):
                exit_code = pilot_cli.main(argv, compare)
            report = json.loads(output.read_text(encoding="utf-8"))
        self.assertEqual(exit_code, 2)
        self.assertEqual(report["status"], "refused")
        self.assertEqual(report["failures"], ["boundary audit missing"])

    def test_authorization_runtime_pins_bundle_hashes_and_rust_receipts(self) -> None:
        import shutil
        import run_rust_h0_reference as rust_runner

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for relative in (
                gate_runner.SOURCE_MODEL_RELATIVE,
                gate_runner.MANIFEST_RELATIVE,
                gate_runner.BOUNDARY_AUDIT_RELATIVE,
                gate_runner.MAPPER_AUDIT_RELATIVE,
            ):
                context_target = root / relative
                context_target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(ROOT / relative, context_target)
            manifest = ROOT / "tests/references/gismo_elasticity/manifests/fieldcraft_x64_y64_h0.json"
            index = ROOT / "tests/references/gismo_elasticity/manifests/index.json"
            sequence = ROOT / "docs/results/rust-gismo-fieldcraft-h0-pilot-sequence.md"
            boundary = ROOT / "tests/references/gismo_elasticity/boundary_load_audit.json"
            environment_path, gate_path, auth_path = (root / name for name in ("campaign_environment.json", "pre_run_gate.json", "authorization.json"))
            job_target = root / gate_runner.MECHANICAL_JOB_RELATIVE
            job_target.parent.mkdir(parents=True)
            shutil.copyfile(ROOT / gate_runner.MECHANICAL_JOB_RELATIVE, job_target)
            binary_paths = {}
            binary_pins = {}
            for i, name in enumerate(("gismo_mechanics", "rust_h0_assembly", "frozen_rust_cli")):
                path = root / f"bin-{name}"
                path.write_bytes(f"synthetic executable {name}".encode())
                path.chmod(0o755)
                binary_paths[name] = path
                binary_pins[name] = provenance.sha256_file(path)
            oracle_path = root / gate_runner.ORACLE_ENVIRONMENT_RELATIVE
            oracle_path.parent.mkdir(parents=True, exist_ok=True)
            oracle_path.write_bytes(b'{"synthetic_oracle":true}')
            environment = {
                "schema": "fieldcraft_campaign_environment_v1",
                "pinned_sources": {
                    "gismo": {"head": provenance.EXPECTED_GISMO},
                    "gsElasticity": {"head": provenance.EXPECTED_GSELASTICITY},
                },
                "campaign_executables": {
                    "gismo_campaign_mechanics_driver": {"path": str(binary_paths["gismo_mechanics"]), "sha256": binary_pins["gismo_mechanics"]},
                    "rust_h0_assembly_driver": {"path": str(binary_paths["rust_h0_assembly"]), "sha256": binary_pins["rust_h0_assembly"]},
                    "rust_cli": {"path": str(binary_paths["frozen_rust_cli"]), "sha256": binary_pins["frozen_rust_cli"]},
                },
            }
            environment_path.write_text(json.dumps(environment), encoding="utf-8")
            environment_sha = provenance.sha256_file(environment_path)
            gate_path.write_text(json.dumps({
                "schema": "fieldcraft_elasticity_pre_run_gate_status_v1",
                "frozen_protocol_commit": gate_runner.PROTOCOL_COMMIT,
                "frozen_input_revision": gate_runner.INPUT_REVISION,
                "pilot_sequence_sha256": provenance.sha256_file(sequence),
                "fieldcraft_solve_enabled": True,
                "passed": {"campaign_environment_snapshot": {
                    "campaign_launch_allowed": True, "gismo_campaign_mechanics_binary_pinned": True,
                    "file_sha256": environment_sha,
                }},
            }), encoding="utf-8")
            current = {
                "manifest": provenance.sha256_file(manifest),
                "manifest_index": provenance.sha256_file(index),
                "pilot_sequence": provenance.sha256_file(sequence),
                "campaign_environment": environment_sha,
                "gismo_mapper_audit": provenance.sha256_file(ROOT / gate_runner.MAPPER_AUDIT_RELATIVE),
                "boundary_load_audit": provenance.sha256_file(boundary),
                "source_model": provenance.sha256_file(ROOT / gate_runner.SOURCE_MODEL_RELATIVE),
                "oracle_environment": provenance.sha256_file(oracle_path),
                "runner": provenance.sha256_file(ROOT / gate_runner.RUNNER_RELATIVE),
            }
            bundle_pins = {
                f"q{q}": {name: f"{q:02x}" * 32 for name in provenance.EXPECTED_BUNDLE_FILES}
                for q in (16, 32)
            }
            commands = {}
            for q in (16, 32):
                commands[f"scipy_q{q}"] = ["scipy-runner", "--quadrature-order", str(q)]
                commands[f"rust_q{q}"] = [str(binary_paths["frozen_rust_cli"]), "solve-job", str(q)]
                commands[f"rust_assembly_q{q}"] = [str(binary_paths["rust_h0_assembly"]), "assemble", str(q)]
                commands[f"gismo_q{q}"] = [str(binary_paths["gismo_mechanics"]), "run", "--quadrature-order", str(q), "--bundle", str(root / f"bundle-q{q}")]
            authorization = {
                "schema": "fieldcraft_h0_pilot_authorization_v1", "status": "authorized",
                "fieldcraft_h0_pilot_authorized": True, "case": "x64_y64", "level": 0,
                "quadrature_orders": [16, 32],
                "manifest_sha256": current["manifest"], "pilot_sequence_sha256": current["pilot_sequence"],
                "evidence": {key: True for key in provenance.EXPECTED_EVIDENCE},
                "input_sha256": {}, "binary_sha256": binary_pins,
                "bundle_file_sha256": bundle_pins, "commands": commands,
            }
            with patch.object(provenance, "comparator_digest", return_value="c" * 64):
                authorization["input_sha256"] = {**current, "pilot_comparator": "c" * 64}
                auth_path.write_text(json.dumps(authorization), encoding="utf-8")
                auth_sha = provenance.sha256_file(auth_path)
                records = {name: {} for name in ("scipy", "rust_assembly", "rust_solve", "gismo")}
                result_paths = {name: {} for name in ("rust_assembly", "rust_solve", "gismo")}
                rust_receipts = {}
                for q in (16, 32):
                    records["scipy"][q] = {
                        "authorization_record_sha256": auth_sha, "campaign_environment_sha256": environment_sha,
                        "oracle_environment_sha256": current["oracle_environment"], "pilot_sequence_sha256": current["pilot_sequence"],
                        "runner_sha256": current["runner"], "bundle_file_sha256": bundle_pins[f"q{q}"],
                        "binary_sha256": binary_pins, "command_argv": commands[f"scipy_q{q}"],
                    }
                    assembly = {
                        "schema": "rust_gismo_fieldcraft_h0_assembly_v1", "case": "x64_y64", "level": 0,
                        "quadrature_order": q,
                        "source_manifest_sha256": current["manifest"], "authorization_record_sha256": auth_sha,
                        "mechanics_solved": False,
                    }
                    records["rust_assembly"][q] = assembly
                    assembly_path = root / f"rust-assembly-q{q}.json"
                    assembly_path.write_text(json.dumps(assembly), encoding="utf-8")
                    result_paths["rust_assembly"][q] = assembly_path
                    solved = {"schema": "solidcraft_mechanical_result_v1", "job": {"order": q}}
                    records["rust_solve"][q] = solved
                    solved_path = root / f"rust-solve-q{q}.json"
                    solved_path.write_text(json.dumps(solved), encoding="utf-8")
                    result_paths["rust_solve"][q] = solved_path
                    gismo = {
                        "schema": "gismo_fieldcraft_elasticity_run_v1", "binary_sha256": binary_pins["gismo_mechanics"],
                        "gismo_source_sha": provenance.EXPECTED_GISMO, "gselasticity_source_sha": provenance.EXPECTED_GSELASTICITY,
                        "authorization_record_sha256": auth_sha,
                        "pilot_sequence_sha256": current["pilot_sequence"],
                        "command_argv": commands[f"gismo_q{q}"],
                        "input_hashes": {provenance.OUTPUT_BUNDLE_FIELDS[name]: digest for name, digest in bundle_pins[f"q{q}"].items()},
                    }
                    records["gismo"][q] = gismo
                    gismo_path = root / f"gismo-q{q}.json"
                    gismo["output_path"] = str(gismo_path)
                    gismo_path.write_text(json.dumps(gismo), encoding="utf-8")
                    result_paths["gismo"][q] = gismo_path
                    q_job = rust_runner._job_bytes_at_order(
                        job_target.read_bytes(), q, root=root
                    )
                    rust_receipt = {
                        "status": "solved", "quadrature_order": q, "authorization_record_sha256": auth_sha,
                        "result_schema": solved["schema"], "result_path": str(solved_path.resolve()),
                        "result_sha256": provenance.sha256_file(solved_path), "job_sha256": provenance.sha256_bytes(q_job),
                        "model_sha256": current["source_model"], "command_argv": commands[f"rust_q{q}"],
                        "assembly_result_path": str(assembly_path.resolve()),
                        "assembly_result_sha256": provenance.sha256_file(assembly_path),
                        "assembly_command_argv": commands[f"rust_assembly_q{q}"],
                        "assembly_result_schema": assembly["schema"], "assembly_mechanics_solved": False,
                    }
                    receipt_path = root / f"rust-receipt-q{q}.json"
                    receipt_path.write_text(json.dumps(rust_receipt), encoding="utf-8")
                    rust_receipts[q] = receipt_path
                with patch.object(gate_runner, "_current_input_hashes", return_value=current), \
                        patch.object(gate_runner, "_read_pinned_campaign_binaries", return_value=(binary_pins, environment)), \
                        patch.object(gate_runner, "MANIFEST_INDEX_SHA256", current["manifest_index"]), \
                        patch.object(gate_runner, "_verify_authorized_bundle_directories", return_value={"q16": "ok", "q32": "ok"}):
                    options = dict(
                        root=root, authorization_path=auth_path, gate_path=gate_path, environment_path=environment_path,
                        sequence_path=sequence, manifest_path=manifest, index_path=index, boundary_audit_path=boundary,
                        result_paths=result_paths, receipt_paths=rust_receipts, records=records,
                    )
                    report = provenance.validate_provenance(**options)
                    self.assertEqual(report["authorization_record_sha256"], auth_sha)
                    self.assertEqual(report["rust_solve_receipts"]["q16"]["result_sha256"], provenance.sha256_file(result_paths["rust_solve"][16]))
                    for engine, field, bad_value, message in (
                        ("scipy", "command_argv", ["forged-scipy"], "SciPy q16 command argv"),
                        ("gismo", "command_argv", ["forged-gismo"], "G+Smo q16 command argv"),
                        ("gismo", "authorization_record_sha256", "0" * 64, "G+Smo q16 output references"),
                        ("gismo", "output_path", "forged-output.json", "G+Smo q16 output path attestation"),
                    ):
                        original = records[engine][16][field]
                        records[engine][16][field] = bad_value
                        with self.assertRaisesRegex(provenance.ProvenanceError, re.escape(message)):
                            provenance.validate_provenance(**options)
                        records[engine][16][field] = original
                    rust_receipt_data = json.loads(rust_receipts[16].read_text())
                    rust_receipt_data["authorization_record_sha256"] = "0" * 64
                    rust_receipts[16].write_text(json.dumps(rust_receipt_data))
                    with self.assertRaisesRegex(provenance.ProvenanceError, "authorization record"):
                        provenance.validate_provenance(**options)


if __name__ == "__main__":
    unittest.main()
