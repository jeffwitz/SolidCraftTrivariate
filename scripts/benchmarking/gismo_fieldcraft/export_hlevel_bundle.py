#!/usr/bin/env python3
"""Export indexed x64_y64 h-level Q2 manifests as solver-neutral G+Smo bundles.

This adapter transfers exact rational controls and canonical interface maps to
binary64 G+Smo XML. It creates geometry, boundary, and analysis maps only; it
does not assemble or solve mechanics, and it does not emit the h0-specific
export-audit schema.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import shutil
import tempfile
from pathlib import Path
from typing import Any

_H0_PATH = Path(__file__).with_name("export_h0_bundle.py")
_H0_SPEC = importlib.util.spec_from_file_location("_fieldcraft_h0_bundle", _H0_PATH)
if _H0_SPEC is None or _H0_SPEC.loader is None:
    raise RuntimeError("could not load shared frozen h0 bundle primitives")
h0 = importlib.util.module_from_spec(_H0_SPEC)
_H0_SPEC.loader.exec_module(h0)


MANIFEST_SCHEMA = "fieldcraft_rational_q2_c0_manifest_v1"
INDEX_SCHEMA = "fieldcraft_rational_q2_c0_manifest_index_v1"
MAPPER_SCHEMA = "fieldcraft_gismo_dof_mapper_audit_v1"
FROZEN_PROTOCOL_COMMIT = "17cb84e39a15d44f8fa58e248790ad2de18fdeba"
FROZEN_INPUT_REVISION = "8f9639ebc8ab888918dc3722b052476c25911287"
MANIFEST_INDEX_SHA256 = "79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7"
GENERATOR_SHA256 = "7f5ac16498bc3f157d8a7173acbe0dc428c9bda8ac9cddbf6bddb9cae0a2afdc"
MAPPER_AUDIT_SHA256 = "df3476d40cd831c0c5cce032db14d4cfeb20eeb966900e5f3e9b3118d890e59a"
H3_PIN_SCHEMA = "gismo_fieldcraft_h3_bundle_input_pins_v1"
H3_PIN_FILENAME = "manifests/h3/export-pins.json"
OUTPUT_NAMES = (
    "geometry.xml",
    "geometry-map.json",
    "boundary-map.json",
    "analysis-map.json",
    "source-manifest.json",
)
Q_ORDER_CHOICES = (16, 32)


class BundleError(ValueError):
    """An indexed level manifest cannot be represented without information loss."""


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


def _integer(value: Any) -> bool:
    return type(value) is int


def _indexed_entry(index: dict[str, Any], level: int) -> dict[str, Any]:
    path = f"fieldcraft_x64_y64_h{level}.json"
    entries = [item for item in index.get("entries", []) if isinstance(item, dict) and item.get("path") == path]
    if len(entries) != 1:
        raise BundleError(f"frozen index must contain exactly one entry for {path}")
    entry = entries[0]
    if entry.get("case") != "x64_y64" or entry.get("level") != level or entry.get("case_set") != "corpus":
        raise BundleError("indexed input is not the requested x64_y64 corpus level")
    return entry


def validate_index(
    index: dict[str, Any],
    *,
    protocol_commit: str = FROZEN_PROTOCOL_COMMIT,
    input_revision: str = FROZEN_INPUT_REVISION,
    generator_sha256: str = GENERATOR_SHA256,
) -> None:
    if index.get("schema") != INDEX_SCHEMA:
        raise BundleError("unsupported frozen manifest index schema")
    if index.get("frozen_protocol_commit") != protocol_commit:
        raise BundleError("manifest index protocol commit differs from frozen inputs")
    if index.get("frozen_input_revision") != input_revision:
        raise BundleError("manifest index input revision differs from frozen inputs")
    if index.get("generator_sha256") != generator_sha256:
        raise BundleError("manifest index generator hash differs from frozen inputs")


def validate_manifest_header(
    manifest: dict[str, Any],
    indexed: dict[str, Any],
    level: int,
    *,
    protocol_commit: str = FROZEN_PROTOCOL_COMMIT,
    input_revision: str = FROZEN_INPUT_REVISION,
    generator_sha256: str = GENERATOR_SHA256,
) -> None:
    if manifest.get("schema") != MANIFEST_SCHEMA:
        raise BundleError("unsupported manifest schema")
    if manifest.get("case") != "x64_y64" or manifest.get("case_set") != "corpus":
        raise BundleError("adapter accepts indexed x64_y64 corpus manifests only")
    if manifest.get("frozen_protocol_commit") != protocol_commit:
        raise BundleError("manifest protocol commit differs from frozen inputs")
    if manifest.get("frozen_input_revision") != input_revision:
        raise BundleError("manifest input revision differs from frozen inputs")
    if manifest.get("generator_sha256") != generator_sha256:
        raise BundleError("manifest generator hash differs from frozen inputs")
    space = manifest.get("space")
    if not isinstance(space, dict) or space.get("level") != level:
        raise BundleError("manifest level does not match the requested indexed level")
    if (
        space.get("basis") != "rational_tensor_product_bernstein_q2"
        or space.get("degree") != [2, 2, 2]
        or space.get("continuity") != "C0"
        or space.get("local_control_order") != "u-major_v-middle_w-fastest"
    ):
        raise BundleError("unsupported level space; expected rational tensor Q2 C0 controls")
    if manifest.get("mapping_hashes") != {
        "rust": indexed.get("rust_map_sha256"),
        "gismo_expected": indexed.get("gismo_expected_map_sha256"),
    }:
        raise BundleError("manifest canonical map hashes differ from the frozen index")
    if indexed.get("manifest_sha256") is None:
        raise BundleError("frozen index entry is missing its manifest digest")
    if indexed.get("cells") != len(manifest.get("cells", [])):
        raise BundleError("indexed cell count differs from the manifest")
    if indexed.get("scalar_ndof") != space.get("scalar_ndof"):
        raise BundleError("indexed scalar DOF count differs from the manifest")


def _side(item: Any, patch_ids: dict[str, int], label: str) -> tuple[str, str]:
    if not isinstance(item, dict):
        raise BundleError(f"{label} must be an object")
    patch = item.get("patch")
    side = item.get("side")
    if patch not in patch_ids:
        raise BundleError(f"{label} references an unknown patch")
    if not isinstance(side, str) or len(side) != 2 or side[0] not in "uvw" or side[1] not in "01":
        raise BundleError(f"{label} has an invalid tensor side")
    return patch, side


def _face_local_index(axis: int, upper: bool, a: int, b: int) -> int:
    coordinates = [0, 0, 0]
    tangent = [value for value in range(3) if value != axis]
    coordinates[axis] = 2 if upper else 0
    coordinates[tangent[0]] = a
    coordinates[tangent[1]] = b
    u, v, w = coordinates
    return (u * 3 + v) * 3 + w


def validate_manifest_topology(manifest: dict[str, Any]) -> None:
    cells = manifest.get("cells")
    c0_faces = manifest.get("c0_faces")
    boundary_faces = manifest.get("boundary_faces")
    if not isinstance(cells, list) or not cells or not isinstance(c0_faces, list) or not isinstance(boundary_faces, list):
        raise BundleError("manifest cells, interfaces, or boundary faces are missing")
    scalar_count = manifest["space"].get("scalar_ndof")
    if not _integer(scalar_count) or scalar_count <= 0:
        raise BundleError("manifest scalar DOF count is invalid")

    patch_ids = [cell.get("id") if isinstance(cell, dict) else None for cell in cells]
    if any(not isinstance(value, str) or not value for value in patch_ids) or len(set(patch_ids)) != len(cells):
        raise BundleError("manifest patch identities are invalid or duplicated")
    by_id = {cell_id: cell for cell_id, cell in zip(patch_ids, cells, strict=True)}
    for cell in cells:
        controls = cell.get("controls_homogeneous")
        dofs = cell.get("scalar_dofs")
        if cell.get("degrees") != [2, 2, 2] or not isinstance(controls, list) or len(controls) != 27:
            raise BundleError(f"invalid Q2 control net in {cell.get('id')}")
        if not isinstance(dofs, list) or len(dofs) != 27 or len(set(dofs)) != 27:
            raise BundleError(f"invalid local Q2 map in {cell.get('id')}")
        for control in controls:
            if not isinstance(control, list) or len(control) != 4 or any(not _integer(value) for value in control):
                raise BundleError(f"invalid homogeneous control in {cell.get('id')}")
            if control[3] <= 0:
                raise BundleError(f"nonpositive rational weight in {cell.get('id')}")
        if any(not _integer(value) or not 0 <= value < scalar_count for value in dofs):
            raise BundleError(f"out-of-range canonical scalar map in {cell.get('id')}")
    local_ids = [value for cell in cells for value in cell["scalar_dofs"]]
    if set(local_ids) != set(range(scalar_count)):
        raise BundleError("canonical scalar map does not cover the manifest DOFs")

    occupied: set[tuple[str, str]] = set()
    for interface in c0_faces:
        if not isinstance(interface, dict):
            raise BundleError("C0 interface must be an object")
        first = _side(interface.get("first"), by_id, "C0 interface first side")
        second = _side(interface.get("second"), by_id, "C0 interface second side")
        orientation = interface.get("orientation")
        if not isinstance(orientation, dict) or set(orientation) != {"swap", "flip_first", "flip_second"}:
            raise BundleError("C0 orientation must explicitly contain swap and both flips")
        if any(type(value) is not bool for value in orientation.values()):
            raise BundleError("C0 orientation flags must be booleans")
        if first == second or first in occupied or second in occupied:
            raise BundleError("a whole patch side is assigned to multiple interfaces")
        occupied.update((first, second))
        pairs = interface.get("local_node_pairs")
        if not isinstance(pairs, list) or len(pairs) != 9:
            raise BundleError("each Q2 C0 face must carry nine local node pairs")
        first_axis, first_upper = "uvw".index(first[1][0]), first[1][1] == "1"
        second_axis, second_upper = "uvw".index(second[1][0]), second[1][1] == "1"
        expected_pairs = []
        for i in range(3):
            for j in range(3):
                a = 2 - i if orientation["flip_first"] else i
                b = 2 - j if orientation["flip_second"] else j
                r, c = (b, a) if orientation["swap"] else (a, b)
                expected_pairs.append([
                    _face_local_index(first_axis, first_upper, i, j),
                    _face_local_index(second_axis, second_upper, r, c),
                ])
        if pairs != expected_pairs:
            raise BundleError("C0 node pairs do not match the stored sides and orientation")
        first_dofs = by_id[first[0]]["scalar_dofs"]
        second_dofs = by_id[second[0]]["scalar_dofs"]
        if any(first_dofs[a] != second_dofs[b] for a, b in pairs):
            raise BundleError("manifest C0 pair disagrees with canonical scalar maps")

    boundary_by_key: dict[tuple[str, str], dict[str, Any]] = {}
    for boundary in boundary_faces:
        key = _side(boundary, by_id, "design boundary face")
        if key in occupied or key in boundary_by_key:
            raise BundleError("design boundary face duplicates an interface or another boundary face")
        boundary_by_key[key] = boundary
    expected_sides = {(cell_id, axis + str(end)) for cell_id in patch_ids for axis in "uvw" for end in "01"}
    if occupied | set(boundary_by_key) != expected_sides:
        raise BundleError("interfaces and boundary faces do not partition every patch side")
    sets = manifest.get("frozen_boundary_sets")
    if not isinstance(sets, dict):
        raise BundleError("frozen boundary sets are missing")
    for name in ("support_faces", "load_faces"):
        selected = sets.get(name)
        if not isinstance(selected, list) or not selected:
            raise BundleError(f"frozen boundary set {name} is empty or malformed")
        for item in selected:
            if _side(item, by_id, name) not in boundary_by_key:
                raise BundleError(f"{name} references a non-exterior side")

    mappings = manifest.get("implementation_maps")
    if not isinstance(mappings, dict) or set(mappings) != {"rust", "gismo_expected"}:
        raise BundleError("manifest is missing its Rust/G+Smo canonical maps")
    for name, mapping in mappings.items():
        if not isinstance(mapping, dict) or mapping.get("scalar_ndof") != scalar_count:
            raise BundleError(f"{name} scalar map size differs from the manifest")
        if sha256(canonical_json(mapping)) != manifest["mapping_hashes"][name]:
            raise BundleError(f"{name} canonical map hash mismatch")
        expected_order = [cell["id"] for cell in cells]
        if mapping.get("patch_order") != expected_order:
            raise BundleError(f"{name} patch order differs from frozen manifest order")
        if mapping.get("local_to_global_scalar") != [cell["scalar_dofs"] for cell in cells]:
            raise BundleError(f"{name} local scalar map differs from the cell maps")
    for key in ("patch_order", "local_to_global_scalar", "scalar_ndof", "vector_rule"):
        if mappings["rust"].get(key) != mappings["gismo_expected"].get(key):
            raise BundleError("Rust and G+Smo expected canonical maps differ")


def validate_mapper_audit(
    audit: dict[str, Any], manifest: dict[str, Any], indexed: dict[str, Any], manifest_sha: str, level: int,
    *, protocol_commit: str = FROZEN_PROTOCOL_COMMIT,
    input_revision: str = FROZEN_INPUT_REVISION,
) -> dict[str, Any]:
    if audit.get("schema") != MAPPER_SCHEMA:
        raise BundleError("unsupported G+Smo mapper audit schema")
    if audit.get("frozen_protocol_commit") != protocol_commit or audit.get("frozen_input_revision") != input_revision:
        raise BundleError("G+Smo mapper audit uses different frozen inputs")
    entry = audit.get("entries", {}).get(f"x64_y64_h{level}")
    if not isinstance(entry, dict) or entry.get("manifest_sha256") != manifest_sha:
        raise BundleError("G+Smo mapper audit does not identify this manifest")
    cells = manifest["cells"]
    scalar_count = manifest["space"]["scalar_ndof"]
    counts = {
        "patch_count": len(cells),
        "interface_count": len(manifest["c0_faces"]),
        "boundary_side_count": len(manifest["boundary_faces"]),
        "scalar_dof_count": scalar_count,
        "vector_dof_count": 3 * scalar_count,
    }
    if any(entry.get(key) != value for key, value in counts.items()):
        raise BundleError("G+Smo mapper topology counts differ from the manifest")
    if entry.get("component_scalar_maps_identical") is not True:
        raise BundleError("G+Smo component scalar maps are not identical")
    rows = entry.get("cell_local_to_gismo_scalar")
    gismo_to_rust = entry.get("gismo_scalar_to_rust_canonical")
    if not isinstance(rows, list) or len(rows) != len(cells) or not isinstance(gismo_to_rust, str):
        raise BundleError("G+Smo mapper audit has incomplete local/global maps")
    try:
        permutation = [int(value) for value in gismo_to_rust.split(",")]
        parsed_rows = [[int(value) for value in row.split(",")] for row in rows]
    except (AttributeError, ValueError) as error:
        raise BundleError("G+Smo mapper maps contain malformed integer lists") from error
    if len(permutation) != scalar_count or sorted(permutation) != list(range(scalar_count)):
        raise BundleError("G+Smo-to-Rust scalar map is not a complete bijection")
    if len(parsed_rows) != len(cells) or any(len(row) != 27 for row in parsed_rows):
        raise BundleError("G+Smo mapper local rows do not contain 27 Q2 entries per patch")
    for cell, row in zip(cells, parsed_rows, strict=True):
        if any(not 0 <= value < scalar_count for value in row):
            raise BundleError(f"G+Smo local map has an out-of-range index in {cell['id']}")
        if [permutation[value] for value in row] != cell["scalar_dofs"]:
            raise BundleError(f"G+Smo local map differs from canonical IDs in {cell['id']}")
    vector_maps = entry.get("gismo_scalar_to_rust_canonical_vector_by_component")
    expected_vectors = [[3 * scalar + component for scalar in permutation] for component in range(3)]
    try:
        parsed_vectors = [[int(value) for value in row.split(",")] for row in vector_maps]
    except (TypeError, AttributeError, ValueError) as error:
        raise BundleError("G+Smo vector maps are malformed") from error
    if parsed_vectors != expected_vectors:
        raise BundleError("G+Smo vector maps differ from the canonical interleaved XYZ rule")
    mapping_payload = {
        "case": "x64_y64",
        "level": level,
        "manifest_sha256": manifest_sha,
        "component_scalar_maps_identical": True,
        "gismo_scalar_to_rust_canonical": gismo_to_rust,
        "gismo_scalar_to_rust_canonical_vector_by_component": vector_maps,
        "cell_local_to_gismo_scalar": rows,
    }
    if sha256(canonical_json(mapping_payload)) != entry.get("mapping_sha256"):
        raise BundleError("G+Smo mapper mapping digest mismatch")
    if indexed.get("manifest_sha256") != manifest_sha:
        raise BundleError("mapper audit and frozen index manifest digests differ")
    return entry


def validate_inputs(
    manifest_raw: bytes,
    index_raw: bytes,
    generator_raw: bytes,
    mapper_raw: bytes,
    level: int,
    *,
    pins: dict[str, Any] | None = None,
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any]]:
    if level in (1, 2):
        expected = {
            "index_sha256": MANIFEST_INDEX_SHA256,
            "generator_sha256": GENERATOR_SHA256,
            "mapper_audit_sha256": MAPPER_AUDIT_SHA256,
            "protocol_commit": FROZEN_PROTOCOL_COMMIT,
            "input_revision": FROZEN_INPUT_REVISION,
        }
    elif level == 3:
        expected = validate_h3_pins(pins)
    else:
        raise BundleError("only indexed x64_y64 levels h1, h2, and h3 are admitted")
    if sha256(index_raw) != expected["index_sha256"]:
        raise BundleError("frozen manifest index SHA-256 mismatch")
    if sha256(generator_raw) != expected["generator_sha256"]:
        raise BundleError("frozen manifest generator SHA-256 mismatch")
    if sha256(mapper_raw) != expected["mapper_audit_sha256"]:
        raise BundleError("pinned G+Smo mapper audit SHA-256 mismatch")
    if level == 3 and sha256(manifest_raw) != expected["manifest_sha256"]:
        raise BundleError("h3 manifest SHA-256 mismatch")
    manifest = parse_json(manifest_raw, "manifest")
    index = parse_json(index_raw, "manifest index")
    audit = parse_json(mapper_raw, "G+Smo mapper audit")
    validate_index(
        index,
        protocol_commit=expected["protocol_commit"],
        input_revision=expected["input_revision"],
        generator_sha256=expected["generator_sha256"],
    )
    indexed = _indexed_entry(index, level)
    manifest_sha = sha256(manifest_raw)
    if manifest_sha != indexed.get("manifest_sha256"):
        raise BundleError("manifest SHA-256 differs from frozen index")
    validate_manifest_header(
        manifest,
        indexed,
        level,
        protocol_commit=expected["protocol_commit"],
        input_revision=expected["input_revision"],
        generator_sha256=expected["generator_sha256"],
    )
    validate_manifest_topology(manifest)
    audit_entry = validate_mapper_audit(
        audit,
        manifest,
        indexed,
        manifest_sha,
        level,
        protocol_commit=expected["protocol_commit"],
        input_revision=expected["input_revision"],
    )
    return manifest, index, indexed, audit_entry


def validate_h3_pins(pins: dict[str, Any] | None) -> dict[str, str]:
    if not isinstance(pins, dict) or pins.get("schema") != H3_PIN_SCHEMA:
        raise BundleError("h3 export requires a valid, committed input-pin record")
    keys = (
        "manifest_sha256",
        "index_sha256",
        "generator_sha256",
        "mapper_audit_sha256",
        "protocol_commit",
        "input_revision",
    )
    result: dict[str, str] = {}
    for key in keys:
        value = pins.get(key)
        if not isinstance(value, str) or not value:
            raise BundleError(f"h3 input-pin record is missing {key}")
        result[key] = value
    return result


def analysis_map(
    manifest: dict[str, Any], audit: dict[str, Any], manifest_sha: str, index_sha: str,
    mapper_sha: str, level: int, q_order: int
) -> dict[str, Any]:
    cells = manifest["cells"]
    scalar_count = manifest["space"]["scalar_ndof"]
    scalar_maps = [
        {"patch_id": patch_id, "patch": cell["id"], "local_to_global": cell["scalar_dofs"]}
        for patch_id, cell in enumerate(cells)
    ]
    vector_maps = [
        {
            "patch_id": patch_id,
            "patch": cell["id"],
            "local_to_global_interleaved_xyz": [
                3 * scalar + component for scalar in cell["scalar_dofs"] for component in range(3)
            ],
        }
        for patch_id, cell in enumerate(cells)
    ]
    gismo_rows = [[int(value) for value in row.split(",")] for row in audit["cell_local_to_gismo_scalar"]]
    gismo_to_canonical = [int(value) for value in audit["gismo_scalar_to_rust_canonical"].split(",")]
    canonical_to_gismo = [gismo_to_canonical.index(scalar) for scalar in range(scalar_count)]
    return {
        "schema": "gismo_fieldcraft_analysis_map_v1",
        "source_manifest_sha256": manifest_sha,
        "manifest_index_sha256": index_sha,
        "case": "x64_y64",
        "level": level,
        "patch_order": [cell["id"] for cell in cells],
        "space": {
            "basis": "rational_tensor_product_bernstein_q2",
            "continuity": "C0",
            "degree": [2, 2, 2],
            "scalar_dof_count": scalar_count,
            "vector_dof_count": 3 * scalar_count,
            "local_control_order": "u-major_v-middle_w-fastest",
            "gismo_control_order": "u_fast_then_v_then_w",
            "component_order": ["x", "y", "z"],
            "canonical_vector_rule": "3*canonical_scalar_id+component_index",
        },
        "canonical_scalar_maps": scalar_maps,
        "canonical_vector_maps": vector_maps,
        "gismo_mapper": {
            "audit_sha256": mapper_sha,
            "local_to_global_scalar_by_patch": gismo_rows,
            "global_scalar_to_canonical_scalar": gismo_to_canonical,
            "global_scalar_to_canonical_vector_by_component": [
                [3 * scalar + component for scalar in gismo_to_canonical] for component in range(3)
            ],
            "canonical_scalar_to_global_scalar": canonical_to_gismo,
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
            "scope": f"x64_y64 h{level} bundle export only",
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
    manifest_raw: bytes,
    index_raw: bytes,
    generator_raw: bytes,
    mapper_raw: bytes,
    level: int,
    q_order: int,
    *,
    pins: dict[str, Any] | None = None,
) -> dict[str, bytes]:
    if q_order not in Q_ORDER_CHOICES:
        raise BundleError("quadrature order must be 16 or 32")
    manifest, _index, _indexed, audit = validate_inputs(
        manifest_raw, index_raw, generator_raw, mapper_raw, level, pins=pins
    )
    manifest_sha = sha256(manifest_raw)
    index_sha = sha256(index_raw)
    cells = manifest["cells"]
    xml_bytes = h0.gismo_geometry_xml(manifest)
    geometry_map = {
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
                "degrees": cell["degrees"],
                "shape": [3, 3, 3],
                "active_domain": [[[0, 1], [1, 1]] for _ in range(3)],
                "knots": [[[0, 1], [0, 1], [0, 1], [1, 1], [1, 1], [1, 1]] for _ in range(3)],
                "native_weight_gauge_denominator": max(control[3] for control in cell["controls_homogeneous"]),
                "weight_order": "same_as_gismo_control_order",
                "coordinate_order": "control_major_xyz",
            }
            for patch_id, cell in enumerate(cells)
        ],
        "source_manifest_sha256": manifest_sha,
    }
    boundary = h0.boundary_map(manifest, manifest_sha)
    analysis = analysis_map(manifest, audit, manifest_sha, index_sha, sha256(mapper_raw), level, q_order)
    return {
        "geometry.xml": xml_bytes,
        "geometry-map.json": pretty_json(geometry_map),
        "boundary-map.json": pretty_json(boundary),
        "analysis-map.json": pretty_json(analysis),
        "source-manifest.json": manifest_raw,
    }


def write_bundle_atomic(output: Path, files: dict[str, bytes]) -> None:
    output = output.resolve()
    if output.exists():
        raise BundleError(f"output directory already exists: {output}")
    if set(files) != set(OUTPUT_NAMES):
        raise BundleError("internal bundle file set is incomplete")
    output.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f".{output.name}.stage-", dir=output.parent))
    try:
        for name in OUTPUT_NAMES:
            (stage / name).write_bytes(files[name])
        if output.exists():
            raise BundleError(f"output directory appeared during export: {output}")
        os.replace(stage, output)
    except Exception:
        shutil.rmtree(stage, ignore_errors=True)
        raise


def default_paths(root: Path, level: int) -> tuple[Path, Path, Path, Path]:
    reference = root / "tests/references/gismo_elasticity"
    manifests = reference / "manifests"
    if level == 3:
        h3 = manifests / "h3"
        return (
            h3 / "fieldcraft_x64_y64_h3.json",
            h3 / "index.json",
            root / "scripts/benchmarking/gismo_fieldcraft/manifest_h3.py",
            reference / "fieldcraft_h3_gismo_mapper_audit.json",
        )
    return (
        manifests / f"fieldcraft_x64_y64_h{level}.json",
        manifests / "index.json",
        root / "scripts/benchmarking/gismo_fieldcraft/manifest.py",
        reference / "gismo_mapper_audit.json",
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, required=True, choices=(1, 2, 3), help="indexed uniform refinement level")
    parser.add_argument("--output", type=Path, required=True, help="new output directory; existing paths are refused")
    parser.add_argument("--quadrature-order", type=int, choices=Q_ORDER_CHOICES, default=16,
                        help="metadata request only; no mechanics assembly or solve is performed")
    args = parser.parse_args(argv)
    root = Path(__file__).resolve().parents[3]
    manifest_path, index_path, generator_path, mapper_path = default_paths(root, args.level)
    try:
        pins = None
        if args.level == 3:
            pins = parse_json(
                (root / "tests/references/gismo_elasticity" / H3_PIN_FILENAME).read_bytes(),
                "h3 input pins",
            )
        files = make_bundle_bytes(
            manifest_path.read_bytes(), index_path.read_bytes(), generator_path.read_bytes(),
            mapper_path.read_bytes(), args.level, args.quadrature_order, pins=pins,
        )
        write_bundle_atomic(args.output, files)
    except (OSError, BundleError) as error:
        parser.error(str(error))
    manifest_sha = sha256(manifest_path.read_bytes())
    print(f"wrote {len(files)} level h{args.level} G+Smo bundle files to {args.output.resolve()}")
    print(f"manifest_sha256={manifest_sha} qA=0 qB={args.quadrature_order} mechanics_solved=false")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
