#!/usr/bin/env python3
"""Export the frozen FieldCraft x64_y64 h0 Q2 manifest to a G+Smo bundle.

This is a deterministic geometry/analysis-map adapter. It does not assemble or
solve a mechanics problem. Geometry is converted to binary64 for G+Smo XML;
the frozen rational manifest remains the exact source record.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import shutil
import tempfile
import xml.etree.ElementTree as ET
from fractions import Fraction
from pathlib import Path
from typing import Any


FROZEN_PROTOCOL_COMMIT = "17cb84e39a15d44f8fa58e248790ad2de18fdeba"
FROZEN_INPUT_REVISION = "8f9639ebc8ab888918dc3722b052476c25911287"
MANIFEST_INDEX_SHA256 = "79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7"
MANIFEST_SHA256 = "44bfb65d8ad672c1184cfa76a89df75db3b1d2d3a990f402aef477664d68be36"
GENERATOR_SHA256 = "7f5ac16498bc3f157d8a7173acbe0dc428c9bda8ac9cddbf6bddb9cae0a2afdc"
MAPPER_AUDIT_SHA256 = "df3476d40cd831c0c5cce032db14d4cfeb20eeb966900e5f3e9b3118d890e59a"
MANIFEST_NAME = "fieldcraft_x64_y64_h0.json"
MANIFEST_SCHEMA = "fieldcraft_rational_q2_c0_manifest_v1"
INDEX_NAME = "index.json"
MAPPER_AUDIT_NAME = "gismo_mapper_audit.json"
CELL_COUNT = 10
INTERFACE_COUNT = 11
BOUNDARY_FACE_COUNT = 38
SCALAR_DOF_COUNT = 171
LOCAL_DOF_COUNT = 27
Q_ORDER_CHOICES = (16, 32)
OUTPUT_NAMES = (
    "geometry.xml",
    "geometry-map.json",
    "boundary-map.json",
    "analysis-map.json",
    "export-audit.json",
    "source-manifest.json",
)


class BundleError(ValueError):
    """An input cannot be represented by this frozen h0 adapter."""


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_json(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def pretty_json(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, indent=2, ensure_ascii=True).encode("ascii") + b"\n"


def parse_json(raw: bytes, label: str) -> dict[str, Any]:
    try:
        value = json.loads(raw)
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise BundleError(f"{label} is not valid JSON") from error
    if not isinstance(value, dict):
        raise BundleError(f"{label} must contain a JSON object")
    return value


def verify_frozen_inputs(
    manifest_raw: bytes, index_raw: bytes, generator_raw: bytes, mapper_raw: bytes
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    if sha256(index_raw) != MANIFEST_INDEX_SHA256:
        raise BundleError("frozen manifest index SHA-256 mismatch")
    if sha256(manifest_raw) != MANIFEST_SHA256:
        raise BundleError("frozen h0 manifest SHA-256 mismatch")
    if sha256(generator_raw) != GENERATOR_SHA256:
        raise BundleError("frozen manifest generator SHA-256 mismatch")
    if sha256(mapper_raw) != MAPPER_AUDIT_SHA256:
        raise BundleError("pinned G+Smo mapper audit SHA-256 mismatch")

    index = parse_json(index_raw, "manifest index")
    manifest = parse_json(manifest_raw, "h0 manifest")
    audit = parse_json(mapper_raw, "G+Smo mapper audit")
    indexed = validate_index_entry(index)
    validate_manifest_contract(manifest, indexed)
    audit_entry = validate_mapper_audit_header(audit)
    validate_manifest_topology(manifest)
    validate_mapper_map(manifest, audit_entry)
    return manifest, index, audit_entry


def validate_index_entry(index: dict[str, Any]) -> dict[str, Any]:
    if index.get("frozen_protocol_commit") != FROZEN_PROTOCOL_COMMIT:
        raise BundleError("manifest index protocol commit differs from frozen protocol")
    if index.get("frozen_input_revision") != FROZEN_INPUT_REVISION:
        raise BundleError("manifest index input revision differs from frozen protocol")
    entries = [entry for entry in index.get("entries", []) if entry.get("path") == MANIFEST_NAME]
    if len(entries) != 1 or entries[0].get("manifest_sha256") != MANIFEST_SHA256:
        raise BundleError("frozen index does not identify exactly the expected h0 manifest")
    if entries[0].get("case") != "x64_y64" or entries[0].get("level") != 0:
        raise BundleError("frozen index entry is not x64_y64 h0")
    return entries[0]


def validate_manifest_contract(manifest: dict[str, Any], indexed: dict[str, Any]) -> None:
    if manifest.get("schema") != MANIFEST_SCHEMA:
        raise BundleError("unsupported frozen manifest schema")
    if manifest.get("case") != "x64_y64" or manifest.get("space", {}).get("level") != 0:
        raise BundleError("adapter accepts only the frozen x64_y64 h0 manifest")
    if manifest.get("frozen_protocol_commit") != FROZEN_PROTOCOL_COMMIT:
        raise BundleError("manifest protocol commit differs from frozen protocol")
    if manifest.get("frozen_input_revision") != FROZEN_INPUT_REVISION:
        raise BundleError("manifest input revision differs from frozen protocol")
    if manifest.get("generator_sha256") != GENERATOR_SHA256:
        raise BundleError("manifest generator hash does not match the frozen generator")
    if manifest.get("space", {}).get("basis") != "rational_tensor_product_bernstein_q2":
        raise BundleError("h0 manifest is not a rational Bernstein Q2 space")
    if manifest.get("space", {}).get("degree") != [2, 2, 2]:
        raise BundleError("h0 manifest degrees differ from Q2")
    if manifest.get("space", {}).get("local_control_order") != "u-major_v-middle_w-fastest":
        raise BundleError("unsupported manifest local control order")
    if manifest.get("space", {}).get("scalar_ndof") != SCALAR_DOF_COUNT:
        raise BundleError("h0 scalar DOF count differs from the frozen protocol")
    if len(manifest.get("cells", [])) != CELL_COUNT:
        raise BundleError("h0 cell count differs from the frozen protocol")
    if len(manifest.get("c0_faces", [])) != INTERFACE_COUNT:
        raise BundleError("h0 interface count differs from the frozen protocol")
    if len(manifest.get("boundary_faces", [])) != BOUNDARY_FACE_COUNT:
        raise BundleError("h0 boundary face count differs from the frozen protocol")
    if manifest.get("mapping_hashes") != {
        "rust": indexed.get("rust_map_sha256"),
        "gismo_expected": indexed.get("gismo_expected_map_sha256"),
    }:
        raise BundleError("h0 canonical map hashes differ from the frozen index")
    mappings = manifest.get("implementation_maps", {})
    if set(mappings) != {"rust", "gismo_expected"}:
        raise BundleError("h0 manifest is missing a canonical implementation map")
    for name, mapping in mappings.items():
        expected_hash = manifest["mapping_hashes"][name]
        if sha256(canonical_json(mapping)) != expected_hash:
            raise BundleError(f"{name} canonical map hash mismatch")
        if mapping.get("patch_order") != [cell["id"] for cell in manifest["cells"]]:
            raise BundleError(f"{name} patch order differs from frozen cell order")
        if mapping.get("local_to_global_scalar") != [cell["scalar_dofs"] for cell in manifest["cells"]]:
            raise BundleError(f"{name} local scalar map differs from frozen cell map")
        if mapping.get("scalar_ndof") != SCALAR_DOF_COUNT:
            raise BundleError(f"{name} scalar map size differs from h0")
    if mappings["rust"]["local_to_global_scalar"] != mappings["gismo_expected"]["local_to_global_scalar"]:
        raise BundleError("Rust and G+Smo target canonical maps differ")


def validate_mapper_audit_header(audit: dict[str, Any]) -> dict[str, Any]:
    if audit.get("schema") != "fieldcraft_gismo_dof_mapper_audit_v1":
        raise BundleError("unsupported G+Smo mapper audit schema")
    audit_entry = audit.get("entries", {}).get("x64_y64_h0", {})
    if audit_entry.get("manifest_sha256") != MANIFEST_SHA256:
        raise BundleError("G+Smo mapper audit refers to a different manifest")
    if audit_entry.get("patch_count") != CELL_COUNT or audit_entry.get("interface_count") != INTERFACE_COUNT:
        raise BundleError("G+Smo mapper audit topology counts differ from h0")
    if audit_entry.get("scalar_dof_count") != SCALAR_DOF_COUNT:
        raise BundleError("G+Smo mapper scalar count differs from h0")
    return audit_entry


def validate_manifest_topology(manifest: dict[str, Any]) -> None:
    cells = manifest["cells"]
    patch_ids = [cell.get("id") for cell in cells]
    if any(not isinstance(value, str) or not value for value in patch_ids) or len(set(patch_ids)) != CELL_COUNT:
        raise BundleError("manifest patch identities are invalid or duplicated")
    patch_index = {cell_id: index for index, cell_id in enumerate(patch_ids)}
    for cell in cells:
        if cell.get("degrees") != [2, 2, 2] or len(cell.get("controls_homogeneous", [])) != LOCAL_DOF_COUNT:
            raise BundleError(f"invalid Q2 control net in {cell.get('id')}")
        if len(cell.get("scalar_dofs", [])) != LOCAL_DOF_COUNT:
            raise BundleError(f"invalid canonical scalar map in {cell.get('id')}")
        for control in cell["controls_homogeneous"]:
            if not isinstance(control, list) or len(control) != 4 or any(type(v) is not int for v in control):
                raise BundleError(f"invalid homogeneous control in {cell['id']}")
            if control[3] <= 0:
                raise BundleError(f"nonpositive rational weight in {cell['id']}")
    all_ids = [value for cell in cells for value in cell["scalar_dofs"]]
    if any(type(value) is not int or not 0 <= value < SCALAR_DOF_COUNT for value in all_ids):
        raise BundleError("canonical scalar map has out-of-range or malformed IDs")
    if set(all_ids) != set(range(SCALAR_DOF_COUNT)):
        raise BundleError("canonical scalar map does not cover all frozen scalar IDs")

    def check_side(item: Any, label: str) -> tuple[str, str]:
        if not isinstance(item, dict) or item.get("patch") not in patch_index:
            raise BundleError(f"{label} references an unknown patch")
        side = item.get("side")
        if not isinstance(side, str) or len(side) != 2 or side[0] not in "uvw" or side[1] not in "01":
            raise BundleError(f"{label} has an invalid tensor side")
        return item["patch"], side

    occupied: set[tuple[str, str]] = set()
    for face in manifest["c0_faces"]:
        first = check_side(face.get("first"), "C0 interface first side")
        second = check_side(face.get("second"), "C0 interface second side")
        orientation = face.get("orientation", {})
        if set(orientation) != {"swap", "flip_first", "flip_second"} or any(type(v) is not bool for v in orientation.values()):
            raise BundleError("C0 orientation must explicitly contain swap and both flips")
        if first in occupied or second in occupied:
            raise BundleError("a whole patch side is assigned to more than one interface")
        occupied.update((first, second))
        pairs = face.get("local_node_pairs", [])
        if len(pairs) != 9:
            raise BundleError("each h0 Q2 C0 face must carry nine explicit local node pairs")
        first_cell = cells[patch_index[first[0]]]
        second_cell = cells[patch_index[second[0]]]
        for pair in pairs:
            if not isinstance(pair, list) or len(pair) != 2 or any(type(i) is not int or not 0 <= i < LOCAL_DOF_COUNT for i in pair):
                raise BundleError("malformed local Q2 node pair in C0 interface")
            if first_cell["scalar_dofs"][pair[0]] != second_cell["scalar_dofs"][pair[1]]:
                raise BundleError("manifest C0 pair disagrees with canonical scalar map")

    boundary_key_map: dict[tuple[str, str], dict[str, Any]] = {}
    for face in manifest["boundary_faces"]:
        key = check_side(face, "design boundary face")
        if key in occupied or key in boundary_key_map:
            raise BundleError("design boundary face duplicates an interface or another boundary face")
        boundary_key_map[key] = face
    expected_sides = {(cell_id, axis + str(end)) for cell_id in patch_ids for axis in "uvw" for end in "01"}
    if occupied | set(boundary_key_map) != expected_sides:
        raise BundleError("explicit interfaces and boundary faces do not partition all patch sides")
    for set_name in ("support_faces", "load_faces"):
        selected = manifest.get("frozen_boundary_sets", {}).get(set_name)
        if not isinstance(selected, list) or not selected:
            raise BundleError(f"frozen boundary set {set_name} is empty or malformed")
        for item in selected:
            key = check_side(item, set_name)
            if key not in boundary_key_map:
                raise BundleError(f"{set_name} references a non-exterior side")


def validate_mapper_map(manifest: dict[str, Any], audit: dict[str, Any]) -> None:
    if audit.get("component_scalar_maps_identical") is not True:
        raise BundleError("G+Smo component scalar maps are not identical")
    mapper_rows = audit.get("cell_local_to_gismo_scalar", [])
    canonical_to_gismo = [int(value) for value in audit.get("gismo_scalar_to_rust_canonical", "").split(",") if value]
    if len(mapper_rows) != CELL_COUNT or len(canonical_to_gismo) != SCALAR_DOF_COUNT:
        raise BundleError("G+Smo mapper audit has incomplete local/global maps")
    if sorted(canonical_to_gismo) != list(range(SCALAR_DOF_COUNT)):
        raise BundleError("G+Smo mapper scalar permutation is not bijective")
    for cell, row in zip(manifest["cells"], mapper_rows, strict=True):
        gismo_ids = [int(value) for value in row.split(",")]
        if len(gismo_ids) != LOCAL_DOF_COUNT or any(not 0 <= value < SCALAR_DOF_COUNT for value in gismo_ids):
            raise BundleError(f"invalid G+Smo local map in {cell['id']}")
        if [canonical_to_gismo[value] for value in gismo_ids] != cell["scalar_dofs"]:
            raise BundleError(f"G+Smo mapper map does not match canonical IDs in {cell['id']}")
    vector_maps = audit.get("gismo_scalar_to_rust_canonical_vector_by_component", [])
    expected = [[3 * scalar + component for scalar in canonical_to_gismo] for component in range(3)]
    parsed = [[int(value) for value in row.split(",")] for row in vector_maps]
    if parsed != expected:
        raise BundleError("G+Smo vector-to-canonical maps differ from the frozen interleaved rule")


def gismo_order_indices(shape: tuple[int, int, int]) -> list[int]:
    nu, nv, nw = shape
    return [(u * nv + v) * nw + w for w in range(nw) for v in range(nv) for u in range(nu)]


def fmt_float(value: Fraction) -> str:
    converted = float(value)
    if not math.isfinite(converted) or (value > 0 and converted <= 0):
        raise BundleError("rational geometry is not representable as finite positive binary64")
    return f"{converted:.17e}"


def gismo_geometry_xml(manifest: dict[str, Any]) -> bytes:
    root = ET.Element("xml")
    for patch_id, cell in enumerate(manifest["cells"]):
        geometry = ET.SubElement(root, "Geometry", {"type": "TensorNurbs3", "id": str(patch_id)})
        basis = ET.SubElement(geometry, "Basis", {"type": "TensorNurbsBasis3"})
        tensor = ET.SubElement(basis, "Basis", {"type": "TensorBSplineBasis3"})
        for axis in range(3):
            axis_basis = ET.SubElement(tensor, "Basis", {"type": "BSplineBasis", "index": str(axis)})
            knot_vector = ET.SubElement(axis_basis, "KnotVector", {"degree": "2"})
            knot_vector.text = "0 0 0 1 1 1"
        weights: list[str] = []
        coordinates: list[str] = []
        controls = cell["controls_homogeneous"]
        gauge = max(control[3] for control in controls)
        for native_index in gismo_order_indices((3, 3, 3)):
            hx, hy, hz, weight = controls[native_index]
            weights.append(fmt_float(Fraction(weight, gauge)))
            coordinates.extend(fmt_float(Fraction(value, weight)) for value in (hx, hy, hz))
        weight_element = ET.SubElement(basis, "weights")
        weight_element.text = " ".join(weights)
        coef_element = ET.SubElement(geometry, "coefs", {"geoDim": "3"})
        coef_element.text = "\n" + "\n".join(
            " ".join(coordinates[index:index + 3]) for index in range(0, len(coordinates), 3)
        ) + "\n"
    return ET.tostring(root, encoding="utf-8", xml_declaration=True) + b"\n"


def side_entry(item: dict[str, Any], patch_ids: dict[str, int]) -> dict[str, Any]:
    axis = "uvw".index(item["side"][0])
    tangent_axes = [value for value in range(3) if value != axis]
    return {
        "gismo_id": patch_ids[item["patch"]],
        "native_parent_id": item["patch"],
        "patch_id": patch_ids[item["patch"]],
        "patch": item["patch"],
        "side": item["side"],
        "axis": axis,
        "upper": item["side"][1] == "1",
        "domain": [[[0, 1], [1, 1]] for _ in tangent_axes],
    }


def boundary_map(manifest: dict[str, Any], manifest_sha: str) -> dict[str, Any]:
    patch_ids = {cell["id"]: index for index, cell in enumerate(manifest["cells"])}
    cells = {cell["id"]: cell for cell in manifest["cells"]}
    interfaces = []
    for index, face in enumerate(manifest["c0_faces"]):
        first_cell = cells[face["first"]["patch"]]
        second_cell = cells[face["second"]["patch"]]
        scalar_pairs = [
            [first_cell["scalar_dofs"][left], second_cell["scalar_dofs"][right]]
            for left, right in face["local_node_pairs"]
        ]
        interfaces.append({
            "id": face["kind"],
            "source_order": index,
            "first": side_entry(face["first"], patch_ids),
            "second": side_entry(face["second"], patch_ids),
            "orientation": face["orientation"],
            "continuity": "C0",
            "local_node_pairs_native_order": face["local_node_pairs"],
            "canonical_scalar_pairs": scalar_pairs,
            # This exact ratio is measured in each parent's native source gauge.
            # The XML independently normalizes each patch's weights, so this is
            # not the ratio of the exported XML weights.
            "source_weight_ratio_first_over_second": face["weight_ratio_first_over_second"],
        })
    catalogue = []
    boundary_by_key = {}
    for ordinal, face in enumerate(manifest["boundary_faces"]):
        entry = {
            "boundary_id": ordinal,
            **side_entry(face, patch_ids),
            "root": face["root"],
            "feature": face["feature"],
            "plane_tags": face["plane_tags"],
        }
        catalogue.append(entry)
        boundary_by_key[(face["patch"], face["side"])] = entry
    sets = manifest["frozen_boundary_sets"]
    return {
        "schema": "gismo_boundary_map_v1",
        "source_manifest_sha256": manifest_sha,
        "multipatch_requires_whole_side_interfaces": True,
        "interfaces": interfaces,
        "external_sides": [
            {key: entry[key] for key in ("gismo_id", "native_parent_id", "patch_id", "patch", "axis", "upper")}
            for entry in catalogue
        ],
        "design_boundary_regions": catalogue,
        "support_set": {
            "feature": sets["support_feature"],
            "plane": sets["support_plane"],
            "faces": [boundary_by_key[(item["patch"], item["side"])] for item in sets["support_faces"]],
        },
        "load_set": {
            "feature": sets["load_feature"],
            "plane": sets["load_plane"],
            "faces": [boundary_by_key[(item["patch"], item["side"])] for item in sets["load_faces"]],
        },
    }


def analysis_map(
    manifest: dict[str, Any], audit: dict[str, Any], manifest_sha: str, index_sha: str, q_order: int
) -> dict[str, Any]:
    canonical_scalar = []
    canonical_vector = []
    for patch_id, cell in enumerate(manifest["cells"]):
        scalar = cell["scalar_dofs"]
        canonical_scalar.append({"patch_id": patch_id, "patch": cell["id"], "local_to_global": scalar})
        canonical_vector.append({
            "patch_id": patch_id,
            "patch": cell["id"],
            "local_to_global_interleaved_xyz": [3 * value + component for value in scalar for component in range(3)],
        })
    gismo_scalar = [
        [int(value) for value in row.split(",")]
        for row in audit["cell_local_to_gismo_scalar"]
    ]
    gismo_to_canonical = [int(value) for value in audit["gismo_scalar_to_rust_canonical"].split(",")]
    return {
        "schema": "gismo_fieldcraft_analysis_map_v1",
        "source_manifest_sha256": manifest_sha,
        "manifest_index_sha256": index_sha,
        "case": "x64_y64",
        "level": 0,
        "patch_order": [cell["id"] for cell in manifest["cells"]],
        "space": {
            "basis": "rational_tensor_product_bernstein_q2",
            "continuity": "C0",
            "degree": [2, 2, 2],
            "scalar_dof_count": SCALAR_DOF_COUNT,
            "vector_dof_count": 3 * SCALAR_DOF_COUNT,
            "local_control_order": "u-major_v-middle_w-fastest",
            "gismo_control_order": "u_fast_then_v_then_w",
            "component_order": ["x", "y", "z"],
            "canonical_vector_rule": "3*canonical_scalar_id+component_index",
        },
        "canonical_scalar_maps": canonical_scalar,
        "canonical_vector_maps": canonical_vector,
        "gismo_mapper": {
            "audit_sha256": MAPPER_AUDIT_SHA256,
            "local_to_global_scalar_by_patch": gismo_scalar,
            "global_scalar_to_canonical_scalar": gismo_to_canonical,
            "global_scalar_to_canonical_vector_by_component": [
                [3 * scalar + component for scalar in gismo_to_canonical] for component in range(3)
            ],
            "canonical_scalar_to_global_scalar": [gismo_to_canonical.index(scalar) for scalar in range(SCALAR_DOF_COUNT)],
        },
        "quadrature_request": {
            "family": "Gauss-Legendre",
            "qA": 0,
            "qB": q_order,
            "gismo_options": {"quA": 0, "quB": q_order},
            "requested_order": q_order,
            "volume_points_per_direction": q_order,
            "boundary_points_per_direction": q_order,
            "accepted_orders": list(Q_ORDER_CHOICES),
            "scope": "x64_y64 h0 pilot only",
        },
        "mechanics_job": {
            "formulation": "3D small-strain isotropic linear elasticity in displacement form",
            "material": {"young_mpa": 210000.0, "poisson_ratio": 0.3},
            "support": {"boundary_set": "support_set", "displacement_xyz_mm": [0.0, 0.0, 0.0]},
            "traction": {"boundary_set": "load_set", "traction_xyz_mpa": [6.25, 0.0, 0.0]},
            "body_force_n_per_mm3": [0.0, 0.0, 0.0],
            "units": {"length": "mm", "stress": "MPa", "force": "N", "energy": "N*mm"},
        },
        "mechanics_assembled_or_solved": False,
    }


def make_bundle_bytes(
    manifest_raw: bytes, index_raw: bytes, generator_raw: bytes, mapper_raw: bytes, q_order: int
) -> dict[str, bytes]:
    if q_order not in Q_ORDER_CHOICES:
        raise BundleError("quadrature order must be 16 or 32")
    manifest, index, mapper = verify_frozen_inputs(manifest_raw, index_raw, generator_raw, mapper_raw)
    manifest_sha = sha256(manifest_raw)
    index_sha = sha256(index_raw)
    xml_bytes = gismo_geometry_xml(manifest)
    geom_map = {
        "schema": "gismo_geometry_map_v1",
        "mode": "fieldcraft_frozen_q2_manifest",
        "geometry_type": "TensorNurbs3",
        "parameter_axes": ["u", "v", "w"],
        "native_control_order": "w_fast_then_v_then_u",
        "manifest_control_order": "u-major_v-middle_w-fastest",
        "gismo_control_order": "u_fast_then_v_then_w",
        "gismo_ids": "zero_based_contiguous_ordinals",
        "coordinate_units": "mm",
        "rational_conversion": "physical xyz plus weights normalized by one positive maximum per patch",
        "parents": [
            {
                "gismo_id": patch_id,
                "native_parent_id": cell["id"],
                "source_root": cell["root"],
                "source_index": cell["index"],
                "degrees": [2, 2, 2],
                "shape": [3, 3, 3],
                "active_domain": [[[0, 1], [1, 1]] for _ in range(3)],
                "knots": [[[0, 1], [0, 1], [0, 1], [1, 1], [1, 1], [1, 1]] for _ in range(3)],
                "native_weight_gauge_denominator": max(control[3] for control in cell["controls_homogeneous"]),
                "weight_order": "same_as_gismo_control_order",
                "coordinate_order": "control_major_xyz",
            }
            for patch_id, cell in enumerate(manifest["cells"])
        ],
        "source_manifest_sha256": manifest_sha,
    }
    bmap = boundary_map(manifest, manifest_sha)
    amap = analysis_map(manifest, mapper, manifest_sha, index_sha, q_order)
    files = {
        "geometry.xml": xml_bytes,
        "geometry-map.json": pretty_json(geom_map),
        "boundary-map.json": pretty_json(bmap),
        "analysis-map.json": pretty_json(amap),
        "source-manifest.json": manifest_raw,
    }
    files["export-audit.json"] = pretty_json(build_export_audit(
        manifest_sha, index_sha, generator_raw, mapper_raw, xml_bytes,
        {name: data for name, data in files.items()},
    ))
    return files


def build_export_audit(
    manifest_sha: str,
    index_sha: str,
    generator_raw: bytes,
    mapper_raw: bytes,
    xml_bytes: bytes,
    payload_files: dict[str, bytes],
) -> dict[str, Any]:
    try:
        xml_root = ET.fromstring(xml_bytes)
    except ET.ParseError as error:
        raise BundleError("generated G+Smo XML failed its structural parse") from error
    if len(xml_root.findall("Geometry")) != CELL_COUNT:
        raise BundleError("generated G+Smo XML has an unexpected patch count")
    payload_files = dict(payload_files)
    payload_files["geometry.xml"] = xml_bytes
    amap = json.loads(payload_files["analysis-map.json"])
    audit_payload = {
        "schema": "gismo_fieldcraft_h0_bundle_audit_v1",
        "status": "bundle_exported_not_mechanically_qualified",
        "source_manifest_sha256": manifest_sha,
        "manifest_index_sha256": index_sha,
        "generator_sha256": sha256(generator_raw),
        "gismo_mapper_audit_sha256": sha256(mapper_raw),
        "patch_count": CELL_COUNT,
        "interface_count": INTERFACE_COUNT,
        "boundary_face_count": BOUNDARY_FACE_COUNT,
        "scalar_dof_count": SCALAR_DOF_COUNT,
        "vector_dof_count": 3 * SCALAR_DOF_COUNT,
        "quadrature_request": amap["quadrature_request"],
        "numeric_transfer": {
            "target": "IEEE-754 binary64",
            "rational_source_preserved": True,
            "homogeneous_weight_gauge": "one common positive maximum weight per patch",
            "physical_deviation_bound": None,
        },
        "mechanics_assembled_or_solved": False,
        "limitations": ["This bundle conversion does not qualify geometry coverage or mechanical admissibility."],
    }
    audit_payload["payload_sha256_excluding_audit"] = {
        name: sha256(value) for name, value in sorted(payload_files.items())
    }
    return audit_payload


def write_bundle_atomic(output: Path, files: dict[str, bytes]) -> None:
    output = output.resolve()
    if output.exists():
        raise BundleError(f"output directory already exists: {output}")
    if set(files) != set(OUTPUT_NAMES):
        raise BundleError("internal bundle file set is incomplete")
    parent = output.parent
    parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f".{output.name}.stage-", dir=parent))
    try:
        for name in OUTPUT_NAMES:
            (stage / name).write_bytes(files[name])
        if output.exists():
            raise BundleError(f"output directory appeared during export: {output}")
        os.replace(stage, output)
    except Exception:
        shutil.rmtree(stage, ignore_errors=True)
        raise


def export_bundle_bytes(
    output: Path,
    manifest_raw: bytes,
    index_raw: bytes,
    generator_raw: bytes,
    mapper_raw: bytes,
    q_order: int,
) -> dict[str, bytes]:
    files = make_bundle_bytes(manifest_raw, index_raw, generator_raw, mapper_raw, q_order)
    write_bundle_atomic(output, files)
    return files


def default_paths(root: Path) -> tuple[Path, Path, Path, Path]:
    reference = root / "tests/references/gismo_elasticity"
    manifests = reference / "manifests"
    return (
        manifests / MANIFEST_NAME,
        manifests / INDEX_NAME,
        root / "scripts/benchmarking/gismo_fieldcraft/manifest.py",
        reference / MAPPER_AUDIT_NAME,
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="new output directory; existing directories are refused")
    parser.add_argument("--quadrature-order", type=int, choices=Q_ORDER_CHOICES, default=16,
                        help="metadata request for the downstream h0 run; no solve is performed")
    args = parser.parse_args(argv)
    root = Path(__file__).resolve().parents[3]
    manifest_path, index_path, generator_path, mapper_path = default_paths(root)
    try:
        files = export_bundle_bytes(
            args.output,
            manifest_path.read_bytes(),
            index_path.read_bytes(),
            generator_path.read_bytes(),
            mapper_path.read_bytes(),
            args.quadrature_order,
        )
    except (OSError, BundleError) as error:
        parser.error(str(error))
    print(f"wrote {len(files)} deterministic G+Smo bundle files to {args.output.resolve()}")
    print(f"manifest_sha256={MANIFEST_SHA256} qA=0 qB={args.quadrature_order} mechanics_solved=false")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
