from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
import xml.etree.ElementTree as ET
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
SCRIPT_PATH = ROOT / "scripts/benchmarking/gismo_fieldcraft/export_h0_bundle.py"
SPEC = importlib.util.spec_from_file_location("export_h0_bundle", SCRIPT_PATH)
assert SPEC is not None and SPEC.loader is not None
bundle = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(bundle)


class FrozenH0GismoBundleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.manifest_path, cls.index_path, cls.generator_path, cls.mapper_path = bundle.default_paths(ROOT)
        cls.manifest_raw = cls.manifest_path.read_bytes()
        cls.index_raw = cls.index_path.read_bytes()
        cls.generator_raw = cls.generator_path.read_bytes()
        cls.mapper_raw = cls.mapper_path.read_bytes()
        cls.manifest = json.loads(cls.manifest_raw)

    def make_files(self, q: int = 16) -> dict[str, bytes]:
        return bundle.make_bundle_bytes(
            self.manifest_raw, self.index_raw, self.generator_raw, self.mapper_raw, q
        )

    def test_standard_gismo_xml_roundtrips_rational_controls_and_common_gauge(self) -> None:
        files = self.make_files()
        geometry_map = json.loads(files["geometry-map.json"])
        self.assertEqual(geometry_map["native_control_order"], "w_fast_then_v_then_u")
        self.assertEqual(geometry_map["manifest_control_order"], "u-major_v-middle_w-fastest")
        self.assertEqual(geometry_map["gismo_control_order"], "u_fast_then_v_then_w")
        self.assertEqual(geometry_map["parents"][0]["active_domain"], [[[0, 1], [1, 1]]] * 3)
        self.assertEqual(
            geometry_map["parents"][0]["native_weight_gauge_denominator"],
            max(control[3] for control in self.manifest["cells"][0]["controls_homogeneous"]),
        )
        root = ET.fromstring(files["geometry.xml"])
        geometries = root.findall("Geometry")
        self.assertEqual(len(geometries), 10)
        for patch_id, (geometry, cell) in enumerate(zip(geometries, self.manifest["cells"], strict=True)):
            self.assertEqual(geometry.attrib, {"type": "TensorNurbs3", "id": str(patch_id)})
            basis = geometry.find("Basis")
            self.assertIsNotNone(basis)
            axes = basis.findall("./Basis/Basis")
            self.assertEqual(len(axes), 3)
            for axis, knot_basis in enumerate(axes):
                self.assertEqual(knot_basis.attrib, {"type": "BSplineBasis", "index": str(axis)})
                self.assertEqual(knot_basis.find("KnotVector").attrib["degree"], "2")
                self.assertEqual(knot_basis.findtext("KnotVector").split(), ["0", "0", "0", "1", "1", "1"])

            weights = [float(value) for value in basis.findtext("weights").split()]
            coordinate_rows = [
                [float(value) for value in row.split()]
                for row in geometry.findtext("coefs").splitlines()
                if row.strip()
            ]
            self.assertEqual(len(weights), 27)
            self.assertEqual(len(coordinate_rows), 27)
            self.assertEqual(len(coordinate_rows[0]), 3)
            self.assertAlmostEqual(max(weights), 1.0, places=15)

            gauge = max(control[3] for control in cell["controls_homogeneous"])
            indices = bundle.gismo_order_indices((3, 3, 3))
            for gismo_local, native_local in enumerate(indices):
                hx, hy, hz, weight = cell["controls_homogeneous"][native_local]
                self.assertAlmostEqual(weights[gismo_local], float(Fraction(weight, gauge)), places=15)
                for actual, numerator in zip(coordinate_rows[gismo_local], (hx, hy, hz), strict=True):
                    self.assertAlmostEqual(actual, float(Fraction(numerator, weight)), places=14)

    def test_asymmetric_control_order_is_an_explicit_tensor_permutation(self) -> None:
        controls = [[100 * u + 10 * v + w, 1000 + u, 2000 + v, 3 + u + 2 * v + 5 * w]
                    for u in range(3) for v in range(3) for w in range(3)]
        expected = [(u * 3 + v) * 3 + w for w in range(3) for v in range(3) for u in range(3)]
        order = bundle.gismo_order_indices((3, 3, 3))
        self.assertEqual(order, expected)
        converted = [controls[index] for index in order]
        self.assertEqual(converted[1], controls[9])
        self.assertNotEqual(converted, controls)

    def test_explicit_c0_orientations_boundaries_and_canonical_maps_are_preserved(self) -> None:
        files = self.make_files()
        boundary = json.loads(files["boundary-map.json"])
        analysis = json.loads(files["analysis-map.json"])
        self.assertEqual(len(boundary["interfaces"]), 11)
        self.assertEqual(len(boundary["design_boundary_regions"]), 38)
        self.assertEqual(len(boundary["support_set"]["faces"]), 5)
        self.assertEqual(len(boundary["load_set"]["faces"]), 1)

        source_faces = self.manifest["c0_faces"]
        self.assertEqual(len([face for face in source_faces if face["orientation"]["swap"]]), 2)
        self.assertTrue(any(face["orientation"]["flip_second"] for face in source_faces))
        for actual, expected in zip(boundary["interfaces"], source_faces, strict=True):
            self.assertEqual(actual["orientation"], expected["orientation"])
            self.assertEqual(actual["local_node_pairs_native_order"], expected["local_node_pairs"])
            self.assertEqual(actual["first"]["side"], expected["first"]["side"])
            self.assertEqual(actual["second"]["side"], expected["second"]["side"])
            self.assertEqual(
                actual["source_weight_ratio_first_over_second"],
                expected["weight_ratio_first_over_second"],
            )
            self.assertNotIn("weight_ratio_first_over_second", actual)
            self.assertTrue(all(left == right for left, right in actual["canonical_scalar_pairs"]))

        scalar_maps = analysis["canonical_scalar_maps"]
        vector_maps = analysis["canonical_vector_maps"]
        self.assertEqual(len(scalar_maps), 10)
        self.assertEqual(len(vector_maps), 10)
        for patch, cell in enumerate(self.manifest["cells"]):
            self.assertEqual(scalar_maps[patch]["local_to_global"], cell["scalar_dofs"])
            expected_vector = [3 * scalar + component for scalar in cell["scalar_dofs"] for component in range(3)]
            self.assertEqual(vector_maps[patch]["local_to_global_interleaved_xyz"], expected_vector)
        self.assertEqual(analysis["gismo_mapper"]["audit_sha256"], bundle.MAPPER_AUDIT_SHA256)
        job = analysis["mechanics_job"]
        self.assertEqual(job["material"], {"young_mpa": 210000.0, "poisson_ratio": 0.3})
        self.assertEqual(job["support"]["boundary_set"], "support_set")
        self.assertEqual(job["traction"], {
            "boundary_set": "load_set", "traction_xyz_mpa": [6.25, 0.0, 0.0],
        })

    def test_q16_q32_requests_preserve_quadrature_rule_and_do_not_solve(self) -> None:
        q16 = json.loads(self.make_files(16)["analysis-map.json"])["quadrature_request"]
        q32 = json.loads(self.make_files(32)["analysis-map.json"])["quadrature_request"]
        self.assertEqual((q16["qA"], q16["qB"], q16["requested_order"]), (0, 16, 16))
        self.assertEqual((q32["qA"], q32["qB"], q32["requested_order"]), (0, 32, 32))
        self.assertEqual(q16["gismo_options"], {"quA": 0, "quB": 16})
        self.assertEqual(q32["gismo_options"], {"quA": 0, "quB": 32})
        self.assertEqual(q32["scope"], "x64_y64 h0 pilot only")
        audit = json.loads(self.make_files(32)["export-audit.json"])
        self.assertFalse(audit["mechanics_assembled_or_solved"])
        self.assertEqual(audit["quadrature_request"]["qA"], 0)
        self.assertEqual(audit["quadrature_request"]["qB"], 32)
        with self.assertRaisesRegex(bundle.BundleError, "must be 16 or 32"):
            self.make_files(24)

    def test_q16_q32_bundles_share_geometry_and_only_change_quadrature(self) -> None:
        q16 = self.make_files(16)
        q32 = self.make_files(32)
        for name in (
            "geometry.xml",
            "source-manifest.json",
            "boundary-map.json",
            "geometry-map.json",
        ):
            self.assertEqual(q16[name], q32[name], name)

        analysis16 = json.loads(q16["analysis-map.json"])
        analysis32 = json.loads(q32["analysis-map.json"])
        request16 = analysis16.pop("quadrature_request")
        request32 = analysis32.pop("quadrature_request")
        self.assertNotEqual(request16, request32)
        self.assertEqual(analysis16, analysis32)

        audit16 = json.loads(q16["export-audit.json"])
        audit32 = json.loads(q32["export-audit.json"])
        audit_request16 = audit16.pop("quadrature_request")
        audit_request32 = audit32.pop("quadrature_request")
        self.assertEqual(audit_request16, request16)
        self.assertEqual(audit_request32, request32)
        payload_hashes16 = audit16.pop("payload_sha256_excluding_audit")
        payload_hashes32 = audit32.pop("payload_sha256_excluding_audit")
        self.assertEqual(audit16, audit32)
        self.assertEqual(set(payload_hashes16), set(payload_hashes32))
        changed_payloads = {
            name for name in payload_hashes16 if payload_hashes16[name] != payload_hashes32[name]
        }
        self.assertEqual(changed_payloads, {"analysis-map.json"})

    def test_output_is_deterministic_for_same_requested_order(self) -> None:
        first = self.make_files(16)
        second = self.make_files(16)
        self.assertEqual(first, second)
        self.assertEqual(set(first), set(bundle.OUTPUT_NAMES))

    def test_malformed_frozen_manifest_refuses_atomically(self) -> None:
        malformed = dict(self.manifest)
        malformed["case"] = "other_case"
        bad_bytes = json.dumps(malformed, sort_keys=True, separators=(",", ":")).encode("ascii")
        with tempfile.TemporaryDirectory() as temp_name:
            output = Path(temp_name) / "bundle"
            with self.assertRaisesRegex(bundle.BundleError, "manifest SHA-256 mismatch"):
                bundle.export_bundle_bytes(
                    output, bad_bytes, self.index_raw, self.generator_raw, self.mapper_raw, 16
                )
            self.assertFalse(output.exists())
            self.assertEqual(list(Path(temp_name).iterdir()), [])

    def test_existing_bundle_is_never_overwritten(self) -> None:
        with tempfile.TemporaryDirectory() as temp_name:
            output = Path(temp_name) / "bundle"
            output.mkdir()
            sentinel = output / "owner-data.txt"
            sentinel.write_text("keep", encoding="ascii")
            with self.assertRaisesRegex(bundle.BundleError, "already exists"):
                bundle.export_bundle_bytes(
                    output, self.manifest_raw, self.index_raw, self.generator_raw, self.mapper_raw, 16
                )
            self.assertEqual(sentinel.read_text(encoding="ascii"), "keep")
            self.assertEqual(sorted(path.name for path in output.iterdir()), ["owner-data.txt"])


if __name__ == "__main__":
    unittest.main()
