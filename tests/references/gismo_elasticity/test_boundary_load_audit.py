from __future__ import annotations

import hashlib
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
REFERENCE = Path(__file__).resolve().parent
MANIFESTS = REFERENCE / "manifests"
INDEX_SHA256 = "79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7"
MAPPER_AUDIT_SHA256 = "df3476d40cd831c0c5cce032db14d4cfeb20eeb966900e5f3e9b3118d890e59a"
AUDIT_SHA256 = "de2d4f5c66bf734b061230188da6c065c852f7d96de790c6cfb0cecd9a0ff524"
EXPECTED = {
    "area_mm2": 320.0,
    "resultant_n": [2000.0, 0.0, 0.0],
    "moment_n_mm": [0.0, 40000.0, -100000.0],
}
LEVEL_FACES = {0: (5, 1), 1: (20, 4), 2: (80, 16)}
LEVEL_SELECTED_SCALARS = {0: (30, 9), 1: (100, 25), 2: (360, 81)}
TOL = 1.0e-10

sys.path.insert(0, str(ROOT / "scripts/benchmarking/gismo_fieldcraft"))
import audit_boundary_loads  # noqa: E402


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def max_relative_error(actual: list[float] | float, expected: list[float] | float) -> float:
    import numpy as np

    a = np.asarray(actual, dtype=float)
    b = np.asarray(expected, dtype=float)
    return float(np.max(np.abs(a - b)) / max(1.0, float(np.max(np.abs(b)))))


class BoundaryLoadAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.index_bytes = (MANIFESTS / "index.json").read_bytes()
        cls.index = json.loads(cls.index_bytes)
        cls.report_bytes = (REFERENCE / "boundary_load_audit.json").read_bytes()
        cls.report = json.loads(cls.report_bytes)
        cls.mapper_bytes = (REFERENCE / "gismo_mapper_audit.json").read_bytes()
        cls.mapper = json.loads(cls.mapper_bytes)

    def test_artifact_is_locked_to_protocol_inputs_and_pinned_build(self) -> None:
        self.assertEqual(sha256(self.index_bytes), INDEX_SHA256)
        self.assertEqual(sha256(self.mapper_bytes), MAPPER_AUDIT_SHA256)
        self.assertEqual(sha256(self.report_bytes), AUDIT_SHA256)
        self.assertEqual(self.report["schema"], "fieldcraft_rust_gismo_support_load_audit_v1")
        self.assertEqual(
            self.report["qualification"],
            "neutral_Rust_selector_and_native_Gismo_geometry_q16; no stiffness_assembly_no_solve",
        )
        self.assertEqual(self.report["frozen_protocol_commit"], "17cb84e39a15d44f8fa58e248790ad2de18fdeba")
        self.assertEqual(self.report["frozen_input_revision"], "8f9639ebc8ab888918dc3722b052476c25911287")
        self.assertEqual(self.report["mapper_audit_sha256"], MAPPER_AUDIT_SHA256)
        self.assertFalse(self.report["fieldcraft_stiffness_assembled_or_solved"])
        build = self.report["gismo_build"]
        self.assertEqual(build["gismo_source_sha"], "0cf223f37f1ccb367dd7253937cee01c22ef881e")
        self.assertEqual(build["gselasticity_source_sha"], "48967e96d7c38ec84df62f6cedae275c11a75570")
        self.assertEqual(build["gismo_version"], "26.9.0")
        self.assertEqual(
            build["surface_integral_binary_sha256"],
            "674bffc242f73fce55bdb09e3e0d86c623dd35592a95d7f8b9c04d0d66d7f6d4",
        )
        self.assertEqual(len(self.report["entries"]), 15)

    def test_exact_frozen_and_expanded_face_sets_map_to_both_implementations(self) -> None:
        for indexed in self.index["entries"]:
            name = f"{indexed['case']}_h{indexed['level']}"
            level = indexed["level"]
            manifest_path = MANIFESTS / indexed["path"]
            manifest_bytes = manifest_path.read_bytes()
            with self.subTest(manifest=name):
                self.assertEqual(sha256(manifest_bytes), indexed["manifest_sha256"])
                manifest = audit_boundary_loads.oracle.load_manifest(manifest_path, MANIFESTS / "index.json")
                entry = self.report["entries"][name]
                mapper_entry = self.mapper["entries"][name]
                self.assertEqual(entry["manifest_sha256"], indexed["manifest_sha256"])
                self.assertEqual(entry["patch_count"], {0: 10, 1: 80, 2: 640}[level])

                expected_base = audit_boundary_loads.oracle.load_manifest(
                    MANIFESTS / f"fieldcraft_{indexed['case']}_h0.json", MANIFESTS / "index.json"
                )["frozen_boundary_sets"]
                for key, record_name in (("support_faces", "support"), ("load_faces", "load")):
                    selected = audit_boundary_loads.selector_faces(
                        manifest,
                        audit_boundary_loads.SELECTED_FEATURE,
                        audit_boundary_loads.SUPPORT_PLANE if key == "support_faces" else audit_boundary_loads.LOAD_PLANE,
                    )
                    self.assertEqual(
                        audit_boundary_loads.face_set(selected),
                        audit_boundary_loads.face_set(manifest["frozen_boundary_sets"][key]),
                    )
                    self.assertEqual(
                        audit_boundary_loads.face_set(selected),
                        audit_boundary_loads.expanded_root_faces(expected_base[key], level),
                    )

                    mapping = entry[record_name]
                    self.assertEqual(mapping["faces"], selected)
                    role_index = 1 if record_name == "load" else 0
                    self.assertEqual(mapping["face_count"], LEVEL_FACES[level][role_index])
                    self.assertTrue(mapping["rust_gismo_scalar_sets_equal"])
                    self.assertTrue(mapping["rust_gismo_vector_sets_equal"])
                    self.assertEqual(
                        mapping["scalar_dof_count"],
                        LEVEL_SELECTED_SCALARS[level][role_index],
                    )
                    reconstructed = audit_boundary_loads.expanded_map_ids(manifest, selected, mapper_entry)
                    self.assertEqual(mapping, reconstructed)

    def test_q16_surface_integrals_match_area_resultant_and_moment(self) -> None:
        for indexed in self.index["entries"]:
            name = f"{indexed['case']}_h{indexed['level']}"
            audit = self.report["entries"][name]["q16_surface_integral"]
            with self.subTest(manifest=name):
                self.assertEqual(audit["expected"], EXPECTED)
                self.assertEqual(audit["rule"], "Gauss-Legendre 16x16 per selected boundary span")
                self.assertEqual(audit["traction_mpa"], [6.25, 0.0, 0.0])
                self.assertTrue(audit["all_relative_errors_le_1e-10"])
                for source in ("scipy_independent", "gismo_geometry"):
                    measured = audit[source]
                    for observable in ("area_mm2", "resultant_n", "moment_n_mm"):
                        self.assertLessEqual(max_relative_error(measured[observable], EXPECTED[observable]), TOL)
                for comparison in audit["relative_errors"].values():
                    for error in comparison.values():
                        self.assertLessEqual(error, TOL)


if __name__ == "__main__":
    unittest.main()
