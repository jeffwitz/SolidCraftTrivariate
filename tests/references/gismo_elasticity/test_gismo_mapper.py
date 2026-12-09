from __future__ import annotations

import hashlib
import json
import unittest
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[3]
REFERENCE = Path(__file__).resolve().parent
MANIFESTS = REFERENCE / "manifests"
INDEX_SHA256 = "79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7"
AUDIT_SHA256 = "df3476d40cd831c0c5cce032db14d4cfeb20eeb966900e5f3e9b3118d890e59a"
EXPECTED_CELLS = {0: 10, 1: 80, 2: 640}
EXPECTED_SCALAR_DOFS = {0: 171, 1: 975, 2: 6399}


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_json(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


class GismoDofMapperAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.index_bytes = (MANIFESTS / "index.json").read_bytes()
        cls.index = json.loads(cls.index_bytes)
        cls.report_bytes = (REFERENCE / "gismo_mapper_audit.json").read_bytes()
        cls.report = json.loads(cls.report_bytes)

    def test_report_is_locked_to_protocol_and_pinned_build(self) -> None:
        self.assertEqual(sha256(self.index_bytes), INDEX_SHA256)
        self.assertEqual(sha256(self.report_bytes), AUDIT_SHA256)
        self.assertEqual(self.report["schema"], "fieldcraft_gismo_dof_mapper_audit_v1")
        self.assertEqual(self.report["qualification"], "native_gsDofMapper_pre_run_only_no_assembly_no_solve")
        self.assertEqual(self.report["frozen_protocol_commit"], "17cb84e39a15d44f8fa58e248790ad2de18fdeba")
        self.assertEqual(self.report["frozen_input_revision"], "8f9639ebc8ab888918dc3722b052476c25911287")
        self.assertFalse(self.report["fieldcraft_mechanics_assembled_or_solved"])
        build = self.report["gismo_build"]
        self.assertEqual(build["gismo_source_sha"], "0cf223f37f1ccb367dd7253937cee01c22ef881e")
        self.assertEqual(build["gselasticity_source_sha"], "48967e96d7c38ec84df62f6cedae275c11a75570")
        self.assertEqual(build["gismo_version"], "26.9.0")
        self.assertEqual(
            build["mapper_binary_sha256"],
            "423a08aaf6d7e719c691bacfe65f4e88153e548c96539b9fea38c82713a8e8bc",
        )
        self.assertEqual(build["configuration"], {
            "GISMO_OPTIONAL": "gsElasticity",
            "GISMO_OPTIONAL_HEAD": "OFF",
            "GISMO_WITH_OPENMP": "OFF",
            "GISMO_WITH_PARDISO": "OFF",
        })
        self.assertEqual(len(self.report["entries"]), 15)

    def test_geometry_oracle_and_solve_block_status_are_consistent(self) -> None:
        gate = json.loads((REFERENCE / "fieldcraft_pre_run_gate_status.json").read_bytes())
        geometry_path = ROOT / "docs/results/fieldcraft-compact-current-oracle.json"
        geometry_bytes = geometry_path.read_bytes()
        geometry = json.loads(geometry_bytes)
        self.assertEqual(
            sha256(geometry_bytes),
            "962cb666866372b42aae7a93df3ad67e66a63c979712e7c6313f48470e18a74f",
        )
        self.assertEqual(geometry["status"], "pass")
        self.assertEqual(len(geometry["cases"]), 5)
        for case in geometry["cases"]:
            self.assertEqual(case["rebuild"]["audit"]["status"], "valid")
            self.assertEqual(case["rebuild"]["audit"]["source_certificate"]["status"], "valid")
            self.assertTrue(case["step_oracle"]["qualification_pass"])

        self.assertFalse(gate["fieldcraft_solve_enabled"])
        mapper_gate = gate["passed"]["actual_gismo_mapper_permutation_for_all_15_manifests"]
        self.assertEqual(mapper_gate["sha256"], AUDIT_SHA256)
        self.assertTrue(mapper_gate["all_c0_pairs_equal_for_all_three_components"])
        boundary_gate = gate["passed"]["fieldcraft_support_load_design_face_mapping_and_q16_geometry"]
        self.assertEqual(boundary_gate["status"], "passed")
        self.assertEqual(
            boundary_gate["sha256"],
            "de2d4f5c66bf734b061230188da6c065c852f7d96de790c6cfb0cecd9a0ff524",
        )
        self.assertFalse(boundary_gate["mechanical_assembly_or_solve"])
        self.assertIn("fieldcraft_h0_q16_cross_check", gate["pending"])

    def test_all_native_maps_are_bijective_and_match_rust_canonical_ids(self) -> None:
        for indexed in self.index["entries"]:
            name = f"{indexed['case']}_h{indexed['level']}"
            with self.subTest(manifest=name):
                manifest_path = MANIFESTS / indexed["path"]
                manifest_bytes = manifest_path.read_bytes()
                self.assertEqual(sha256(manifest_bytes), indexed["manifest_sha256"])
                manifest = json.loads(manifest_bytes)
                entry = self.report["entries"][name]
                cell_count = EXPECTED_CELLS[indexed["level"]]
                dof_count = EXPECTED_SCALAR_DOFS[indexed["level"]]
                self.assertEqual(entry["patch_count"], cell_count)
                self.assertEqual(entry["interface_count"], len(manifest["c0_faces"]))
                self.assertEqual(entry["boundary_side_count"], len(manifest["boundary_faces"]))
                self.assertEqual(entry["scalar_dof_count"], dof_count)
                self.assertEqual(entry["vector_dof_count"], 3 * dof_count)
                self.assertEqual(entry["manifest_sha256"], indexed["manifest_sha256"])

                self.assertTrue(entry["component_scalar_maps_identical"])
                scalar_map = [int(value) for value in entry["gismo_scalar_to_rust_canonical"].split(",")]
                local_maps = [
                    [int(value) for value in row.split(",")]
                    for row in entry["cell_local_to_gismo_scalar"]
                ]
                vector_maps = [
                    [int(value) for value in row.split(",")]
                    for row in entry["gismo_scalar_to_rust_canonical_vector_by_component"]
                ]
                self.assertEqual(len(local_maps), cell_count)
                self.assertEqual(sorted(scalar_map), list(range(dof_count)))
                self.assertEqual(len(vector_maps), 3)

                for component in range(3):
                    self.assertEqual(
                        vector_maps[component],
                        [3 * canonical + component for canonical in scalar_map],
                    )

                for patch, cell in enumerate(manifest["cells"]):
                    self.assertEqual(len(local_maps[patch]), 27)
                    for local, gismo_id in enumerate(local_maps[patch]):
                        self.assertEqual(scalar_map[gismo_id], cell["scalar_dofs"][local])

                patch_index = {cell["id"]: ordinal for ordinal, cell in enumerate(manifest["cells"])}
                for face in manifest["c0_faces"]:
                    first = patch_index[face["first"]["patch"]]
                    second = patch_index[face["second"]["patch"]]
                    for first_local, second_local in face["local_node_pairs"]:
                        self.assertEqual(local_maps[first][first_local], local_maps[second][second_local])
                expected_pair_checks = 3 * sum(len(face["local_node_pairs"]) for face in manifest["c0_faces"])
                self.assertEqual(entry["c0_component_pair_checks"], expected_pair_checks)

                mapping_payload = {
                    "case": indexed["case"],
                    "level": indexed["level"],
                    "manifest_sha256": indexed["manifest_sha256"],
                    "component_scalar_maps_identical": entry["component_scalar_maps_identical"],
                    "gismo_scalar_to_rust_canonical": entry["gismo_scalar_to_rust_canonical"],
                    "gismo_scalar_to_rust_canonical_vector_by_component": entry["gismo_scalar_to_rust_canonical_vector_by_component"],
                    "cell_local_to_gismo_scalar": entry["cell_local_to_gismo_scalar"],
                }
                self.assertEqual(entry["mapping_sha256"], sha256(canonical_json(mapping_payload)))


if __name__ == "__main__":
    unittest.main()
