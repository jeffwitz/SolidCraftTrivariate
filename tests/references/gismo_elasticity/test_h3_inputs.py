"""Frozen h3 derivation checks; no mechanics are assembled or solved."""

from __future__ import annotations

import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
REFERENCE = ROOT / "tests/references/gismo_elasticity"
MANIFESTS = REFERENCE / "manifests"
H3_MANIFESTS = MANIFESTS / "h3"
sys.path.insert(0, str(ROOT / "scripts/benchmarking/gismo_fieldcraft"))
sys.path.insert(0, str(REFERENCE))

import manifest_h3  # noqa: E402
import oracle  # noqa: E402


FROZEN_H0_H2_INDEX_SHA256 = "79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7"
H3_COUNTS = {
    "cell_count": 5120,
    "interface_count": 14144,
    "boundary_count": 2432,
    "scalar_ndof": 45951,
    "vector_ndof": 137853,
    "support_faces": 320,
    "load_faces": 64,
}


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


class FieldCraftH3InputTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.index_path = H3_MANIFESTS / "index.json"
        cls.manifest_path = H3_MANIFESTS / "fieldcraft_x64_y64_h3.json"
        cls.index_bytes = cls.index_path.read_bytes()
        cls.manifest_bytes = cls.manifest_path.read_bytes()
        cls.index = json.loads(cls.index_bytes)
        cls.manifest = json.loads(cls.manifest_bytes)

    def test_h3_index_is_separate_and_old_frozen_index_is_unchanged(self) -> None:
        old_index = (MANIFESTS / "index.json").read_bytes()
        self.assertEqual(sha256(old_index), FROZEN_H0_H2_INDEX_SHA256)
        self.assertEqual(len(json.loads(old_index)["entries"]), 15)
        self.assertEqual(len(self.index["entries"]), 1)
        entry = self.index["entries"][0]
        self.assertEqual(entry["case"], "x64_y64")
        self.assertEqual(entry["level"], 3)
        self.assertEqual(entry["path"], self.manifest_path.name)
        self.assertEqual(entry["manifest_sha256"], sha256(self.manifest_bytes))
        self.assertEqual(self.manifest["generator_sha256"], manifest_h3._generator_sha())
        self.assertEqual(self.index["generator_sha256"], manifest_h3._generator_sha())

    def test_h3_exact_source_oracle_and_expected_topology(self) -> None:
        self.assertEqual(self.manifest["space"]["cell_count"], H3_COUNTS["cell_count"])
        self.assertEqual(len(self.manifest["c0_faces"]), H3_COUNTS["interface_count"])
        self.assertEqual(len(self.manifest["boundary_faces"]), H3_COUNTS["boundary_count"])
        self.assertEqual(self.manifest["space"]["scalar_ndof"], H3_COUNTS["scalar_ndof"])
        self.assertEqual(self.manifest["space"]["vector_ndof"], H3_COUNTS["vector_ndof"])
        self.assertEqual(len(self.manifest["frozen_boundary_sets"]["support_faces"]), H3_COUNTS["support_faces"])
        self.assertEqual(len(self.manifest["frozen_boundary_sets"]["load_faces"]), H3_COUNTS["load_faces"])

        old_scalar = oracle.EXPECTED_SCALAR_DOFS
        old_interfaces = oracle.EXPECTED_FACE_PAIRS
        oracle.EXPECTED_SCALAR_DOFS = {**old_scalar, 3: H3_COUNTS["scalar_ndof"]}
        oracle.EXPECTED_FACE_PAIRS = {**old_interfaces, 3: H3_COUNTS["interface_count"]}
        try:
            loaded = oracle.load_manifest(self.manifest_path, self.index_path)
        finally:
            oracle.EXPECTED_SCALAR_DOFS = old_scalar
            oracle.EXPECTED_FACE_PAIRS = old_interfaces
        self.assertEqual(loaded, self.manifest)

    def test_h3_generator_reproduces_both_frozen_files(self) -> None:
        with tempfile.TemporaryDirectory(prefix="fieldcraft-h3-generator-") as temp_name:
            output = Path(temp_name)
            manifest_h3.write_h3_inputs(ROOT, output)
            self.assertEqual(
                (output / "fieldcraft_x64_y64_h3.json").read_bytes(), self.manifest_bytes
            )
            self.assertEqual((output / "index.json").read_bytes(), self.index_bytes)

    def test_native_gismo_mapper_identifies_every_h3_c0_trace(self) -> None:
        audit_path = REFERENCE / "fieldcraft_h3_gismo_mapper_audit.json"
        audit_bytes = audit_path.read_bytes()
        audit = json.loads(audit_bytes)
        entry = audit["entries"]["x64_y64_h3"]
        self.assertEqual(audit["qualification"], "native_gsDofMapper_h3_pre_run_only_no_assembly_no_solve")
        self.assertFalse(audit["fieldcraft_mechanics_assembled_or_solved"])
        self.assertEqual(entry["manifest_sha256"], sha256(self.manifest_bytes))
        self.assertEqual(entry["patch_count"], H3_COUNTS["cell_count"])
        self.assertEqual(entry["interface_count"], H3_COUNTS["interface_count"])
        self.assertEqual(entry["boundary_side_count"], H3_COUNTS["boundary_count"])
        self.assertEqual(entry["scalar_dof_count"], H3_COUNTS["scalar_ndof"])
        self.assertEqual(entry["vector_dof_count"], H3_COUNTS["vector_ndof"])
        self.assertEqual(entry["c0_component_pair_checks"], H3_COUNTS["interface_count"] * 9 * 3)
        self.assertTrue(entry["component_scalar_maps_identical"])

        scalar_to_canonical = [
            int(value) for value in entry["gismo_scalar_to_rust_canonical"].split(",")
        ]
        self.assertEqual(sorted(scalar_to_canonical), list(range(H3_COUNTS["scalar_ndof"])))
        local_maps = [
            [int(value) for value in row.split(",")]
            for row in entry["cell_local_to_gismo_scalar"]
        ]
        self.assertEqual(len(local_maps), H3_COUNTS["cell_count"])
        self.assertTrue(all(len(row) == 27 for row in local_maps))
        cell_ordinals = {
            cell["id"]: ordinal for ordinal, cell in enumerate(self.manifest["cells"])
        }
        for face in self.manifest["c0_faces"]:
            first = local_maps[cell_ordinals[face["first"]["patch"]]]
            second = local_maps[cell_ordinals[face["second"]["patch"]]]
            for left_local, right_local in face["local_node_pairs"]:
                self.assertEqual(first[left_local], second[right_local])

    def test_h3_boundary_load_selection_and_q16_geometry_have_no_solve(self) -> None:
        report = json.loads(
            (REFERENCE / "fieldcraft_h3_boundary_load_audit.json").read_bytes()
        )
        self.assertFalse(report["fieldcraft_stiffness_assembled_or_solved"])
        self.assertEqual(report["support"]["face_count"], H3_COUNTS["support_faces"])
        self.assertEqual(report["load"]["face_count"], H3_COUNTS["load_faces"])
        surface = report["q16_surface_integral"]
        self.assertEqual(surface["rule"], "Gauss-Legendre 16x16 per selected boundary span")
        self.assertEqual(surface["expected_analytic"]["area_mm2"], 320.0)
        self.assertEqual(surface["expected_analytic"]["resultant_n"], [2000.0, 0.0, 0.0])
        self.assertTrue(
            all(value <= 1.0e-10 for group in surface["relative_errors"].values() for value in group.values())
        )


if __name__ == "__main__":
    unittest.main()
