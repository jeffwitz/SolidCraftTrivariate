from __future__ import annotations

import copy
import importlib.util
import json
import tempfile
import unittest
import xml.etree.ElementTree as ET
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
SCRIPT_PATH = ROOT / "scripts/benchmarking/gismo_fieldcraft/export_hlevel_bundle.py"
SPEC = importlib.util.spec_from_file_location("export_hlevel_bundle", SCRIPT_PATH)
assert SPEC is not None and SPEC.loader is not None
bundle = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(bundle)


class FrozenHLevelGismoBundleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        reference = ROOT / "tests/references/gismo_elasticity"
        manifests = reference / "manifests"
        cls.index_raw = (manifests / "index.json").read_bytes()
        cls.generator_raw = (ROOT / "scripts/benchmarking/gismo_fieldcraft/manifest.py").read_bytes()
        cls.mapper_raw = (reference / "gismo_mapper_audit.json").read_bytes()
        cls.index = json.loads(cls.index_raw)
        cls.mapper = json.loads(cls.mapper_raw)
        cls.manifests = {}
        cls.manifest_raw = {}
        for level in (1, 2):
            raw = (manifests / f"fieldcraft_x64_y64_h{level}.json").read_bytes()
            cls.manifest_raw[level] = raw
            cls.manifests[level] = json.loads(raw)
        h3_reference = reference / "manifests/h3"
        cls.h3_manifest_raw = (h3_reference / "fieldcraft_x64_y64_h3.json").read_bytes()
        cls.h3_manifest = json.loads(cls.h3_manifest_raw)
        cls.h3_index_raw = (h3_reference / "index.json").read_bytes()
        cls.h3_generator_raw = (ROOT / "scripts/benchmarking/gismo_fieldcraft/manifest_h3.py").read_bytes()
        cls.h3_mapper_raw = (reference / "fieldcraft_h3_gismo_mapper_audit.json").read_bytes()
        cls.h3_pins = json.loads((h3_reference / bundle.H3_PIN_FILENAME.split("/")[-1]).read_text())

    def make_files(self, level: int, q: int = 16) -> dict[str, bytes]:
        return bundle.make_bundle_bytes(
            self.manifest_raw[level], self.index_raw, self.generator_raw, self.mapper_raw, level, q
        )

    def test_h3_bundle_uses_separate_pins_and_preserves_audited_dimensions(self) -> None:
        files = bundle.make_bundle_bytes(
            self.h3_manifest_raw,
            self.h3_index_raw,
            self.h3_generator_raw,
            self.h3_mapper_raw,
            3,
            16,
            pins=self.h3_pins,
        )
        self.assertEqual(set(files), set(bundle.OUTPUT_NAMES))
        self.assertEqual(files["source-manifest.json"], self.h3_manifest_raw)
        self.assertEqual(files["geometry.xml"].count(b"<Geometry "), 5120)
        geometry_map = json.loads(files["geometry-map.json"])
        boundary = json.loads(files["boundary-map.json"])
        analysis = json.loads(files["analysis-map.json"])
        self.assertEqual(len(geometry_map["parents"]), 5120)
        self.assertEqual(len(boundary["interfaces"]), 14144)
        self.assertEqual(len(boundary["design_boundary_regions"]), 2432)
        self.assertEqual(analysis["level"], 3)
        self.assertEqual(analysis["space"]["scalar_dof_count"], 45951)
        self.assertEqual(analysis["space"]["vector_dof_count"], 137853)
        self.assertEqual(analysis["gismo_mapper"]["audit_sha256"], bundle.sha256(self.h3_mapper_raw))
        self.assertEqual(analysis["quadrature_request"]["qB"], 16)
        self.assertFalse(analysis["mechanics_assembled_or_solved"])

        incomplete = copy.deepcopy(self.h3_pins)
        incomplete.pop("mapper_audit_sha256")
        with self.assertRaisesRegex(bundle.BundleError, "missing mapper_audit_sha256"):
            bundle.validate_h3_pins(incomplete)

    def test_h1_h2_are_exported_from_indexed_manifest_and_mapper_dimensions(self) -> None:
        for level in (1, 2):
            with self.subTest(level=level):
                manifest = self.manifests[level]
                files = self.make_files(level)
                self.assertEqual(set(files), set(bundle.OUTPUT_NAMES))
                self.assertNotIn("export-audit.json", files)
                self.assertEqual(files["source-manifest.json"], self.manifest_raw[level])

                geometry_map = json.loads(files["geometry-map.json"])
                boundary = json.loads(files["boundary-map.json"])
                analysis = json.loads(files["analysis-map.json"])
                audit = self.mapper["entries"][f"x64_y64_h{level}"]
                cells = manifest["cells"]
                expected_counts = {
                    "patch_count": len(cells),
                    "interface_count": len(manifest["c0_faces"]),
                    "boundary_side_count": len(manifest["boundary_faces"]),
                    "scalar_dof_count": manifest["space"]["scalar_ndof"],
                    "vector_dof_count": 3 * manifest["space"]["scalar_ndof"],
                }
                self.assertEqual(audit["patch_count"], expected_counts["patch_count"])
                self.assertEqual(audit["interface_count"], expected_counts["interface_count"])
                self.assertEqual(audit["boundary_side_count"], expected_counts["boundary_side_count"])
                self.assertEqual(len(geometry_map["parents"]), expected_counts["patch_count"])
                self.assertEqual(len(boundary["interfaces"]), expected_counts["interface_count"])
                self.assertEqual(len(boundary["design_boundary_regions"]), expected_counts["boundary_side_count"])
                self.assertEqual(analysis["space"]["scalar_dof_count"], expected_counts["scalar_dof_count"])
                self.assertEqual(analysis["space"]["vector_dof_count"], expected_counts["vector_dof_count"])
                self.assertEqual(len(analysis["canonical_scalar_maps"]), expected_counts["patch_count"])
                self.assertEqual(len(analysis["canonical_vector_maps"]), expected_counts["patch_count"])
                self.assertEqual(analysis["level"], level)
                self.assertFalse(analysis["mechanics_assembled_or_solved"])
                self.assertEqual(analysis["gismo_mapper"]["audit_sha256"], bundle.MAPPER_AUDIT_SHA256)

                xml_root = ET.fromstring(files["geometry.xml"])
                geometries = xml_root.findall("Geometry")
                self.assertEqual(len(geometries), expected_counts["patch_count"])
                self.assertEqual(
                    geometry_map["parents"],
                    [
                        {
                            "gismo_id": patch_id,
                            "native_parent_id": cell["id"],
                            "source_root": cell["root"],
                            "source_index": cell["index"],
                            "degrees": cell["degrees"],
                            "shape": [3, 3, 3],
                            "active_domain": [[[0, 1], [1, 1]]] * 3,
                            "knots": [[[0, 1], [0, 1], [0, 1], [1, 1], [1, 1], [1, 1]]] * 3,
                            "native_weight_gauge_denominator": max(control[3] for control in cell["controls_homogeneous"]),
                            "weight_order": "same_as_gismo_control_order",
                            "coordinate_order": "control_major_xyz",
                        }
                        for patch_id, cell in enumerate(cells)
                    ],
                )
                for patch_id, (geometry, cell) in enumerate(zip(geometries, cells, strict=True)):
                    self.assertEqual(geometry.attrib["id"], str(patch_id))
                    basis = geometry.find("Basis")
                    self.assertIsNotNone(basis)
                    weights = [float(item) for item in basis.findtext("weights").split()]
                    coordinates = [
                        [float(item) for item in row.split()]
                        for row in geometry.findtext("coefs").splitlines()
                        if row.strip()
                    ]
                    self.assertEqual(len(weights), 27)
                    self.assertEqual(len(coordinates), 27)
                    controls = cell["controls_homogeneous"]
                    gauge = max(control[3] for control in controls)
                    for gismo_local, source_local in enumerate(bundle.h0.gismo_order_indices((3, 3, 3))):
                        hx, hy, hz, weight = controls[source_local]
                        self.assertAlmostEqual(weights[gismo_local], float(Fraction(weight, gauge)), places=14)
                        for actual, numerator in zip(coordinates[gismo_local], (hx, hy, hz), strict=True):
                            self.assertAlmostEqual(actual, float(Fraction(numerator, weight)), places=13)

                for actual, expected in zip(boundary["interfaces"], manifest["c0_faces"], strict=True):
                    self.assertEqual(actual["orientation"], expected["orientation"])
                    self.assertEqual(actual["local_node_pairs_native_order"], expected["local_node_pairs"])
                    self.assertEqual(actual["first"]["patch"], expected["first"]["patch"])
                    self.assertEqual(actual["second"]["patch"], expected["second"]["patch"])
                    self.assertEqual(actual["canonical_scalar_pairs"], [
                        [
                            manifest["cells"][next(i for i, cell in enumerate(cells) if cell["id"] == expected["first"]["patch"])]["scalar_dofs"][left],
                            manifest["cells"][next(i for i, cell in enumerate(cells) if cell["id"] == expected["second"]["patch"])]["scalar_dofs"][right],
                        ]
                        for left, right in expected["local_node_pairs"]
                    ])

    def test_q32_changes_only_analysis_quadrature_metadata(self) -> None:
        for level in (1, 2):
            with self.subTest(level=level):
                q16 = self.make_files(level, 16)
                q32 = self.make_files(level, 32)
                for name in ("geometry.xml", "geometry-map.json", "boundary-map.json", "source-manifest.json"):
                    self.assertEqual(q16[name], q32[name], name)
                analysis16 = json.loads(q16["analysis-map.json"])
                analysis32 = json.loads(q32["analysis-map.json"])
                request16 = analysis16.pop("quadrature_request")
                request32 = analysis32.pop("quadrature_request")
                self.assertEqual(request16["qB"], 16)
                self.assertEqual(request32["qB"], 32)
                self.assertEqual(request16["scope"], f"x64_y64 h{level} bundle export only")
                self.assertEqual(analysis16, analysis32)

    def test_partial_or_misoriented_interfaces_are_refused(self) -> None:
        manifest = copy.deepcopy(self.manifests[1])
        manifest["c0_faces"].pop()
        with self.assertRaisesRegex(bundle.BundleError, "do not partition every patch side"):
            bundle.validate_manifest_topology(manifest)

        manifest = copy.deepcopy(self.manifests[1])
        manifest["c0_faces"][0]["local_node_pairs"].pop()
        with self.assertRaisesRegex(bundle.BundleError, "nine local node pairs"):
            bundle.validate_manifest_topology(manifest)

        manifest = copy.deepcopy(self.manifests[1])
        manifest["c0_faces"][0]["orientation"]["flip_first"] = True
        with self.assertRaisesRegex(bundle.BundleError, "do not match the stored sides and orientation"):
            bundle.validate_manifest_topology(manifest)

    def test_mapper_audit_must_be_complete_and_match_canonical_manifest(self) -> None:
        manifest = self.manifests[1]
        indexed = next(entry for entry in self.index["entries"] if entry["path"] == "fieldcraft_x64_y64_h1.json")
        raw_sha = bundle.sha256(self.manifest_raw[1])
        audit = copy.deepcopy(self.mapper)
        audit["entries"]["x64_y64_h1"]["cell_local_to_gismo_scalar"].pop()
        with self.assertRaisesRegex(bundle.BundleError, "incomplete local/global maps"):
            bundle.validate_mapper_audit(audit, manifest, indexed, raw_sha, 1)

        audit = copy.deepcopy(self.mapper)
        row = audit["entries"]["x64_y64_h1"]["cell_local_to_gismo_scalar"]
        row[0] = ",".join(["0"] * 27)
        with self.assertRaisesRegex(bundle.BundleError, "local map differs from canonical IDs"):
            bundle.validate_mapper_audit(audit, manifest, indexed, raw_sha, 1)

    def test_frozen_inputs_and_atomic_destination_are_enforced(self) -> None:
        with self.assertRaisesRegex(bundle.BundleError, "manifest index SHA-256 mismatch"):
            bundle.make_bundle_bytes(
                self.manifest_raw[1], b"{}", self.generator_raw, self.mapper_raw, 1, 16
            )
        files = self.make_files(1)
        with tempfile.TemporaryDirectory() as temp_name:
            output = Path(temp_name) / "bundle"
            output.mkdir()
            sentinel = output / "owner-data.txt"
            sentinel.write_text("keep", encoding="ascii")
            with self.assertRaisesRegex(bundle.BundleError, "already exists"):
                bundle.write_bundle_atomic(output, files)
            self.assertEqual(sentinel.read_text(encoding="ascii"), "keep")


if __name__ == "__main__":
    unittest.main()
