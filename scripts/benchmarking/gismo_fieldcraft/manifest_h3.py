#!/usr/bin/env python3
"""Build the isolated FieldCraft x64_y64 h3 C0 analysis manifest.

This module deliberately leaves the frozen h0-h2 generator and index untouched.
It reuses the exact cell subdivision, incidence, canonical-DOF and map-hash
primitives from ``manifest.py`` and only adds the h3 envelope and file writer.
It does not assemble or solve a mechanical system.
"""

from __future__ import annotations

import hashlib
import json
import argparse
from pathlib import Path
from typing import Any

import manifest as base


CASE = "x64_y64"
LEVEL = 3
EXPECTED_CELLS = 5120
EXPECTED_INTERFACES = 14144
EXPECTED_BOUNDARY_SIDES = 2432
EXPECTED_SCALAR_DOFS = 45951


def sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def _generator_sha() -> str:
    return sha256_bytes(Path(__file__).read_bytes())


def build_manifest(root: Path) -> dict[str, Any]:
    model, _recipe, recipe_sha, model_sha = base._validate_input(root, CASE)
    cells, by_address = base._build_cells(model, LEVEL)
    faces = base._all_face_pairs(model, cells, by_address, LEVEL)
    scalar_ndof, mapping = base._canonical_dofs(cells, faces)
    boundary = base._boundary_faces(model, by_address, LEVEL)

    if len(cells) != EXPECTED_CELLS:
        raise ValueError(f"unexpected h3 patch count: {len(cells)}")
    if len(faces) != EXPECTED_INTERFACES:
        raise ValueError(f"unexpected h3 C0 interface count: {len(faces)}")
    if len(boundary) != EXPECTED_BOUNDARY_SIDES:
        raise ValueError(f"unexpected h3 exterior-side count: {len(boundary)}")
    if scalar_ndof != EXPECTED_SCALAR_DOFS:
        raise ValueError(f"unexpected h3 scalar DOF count: {scalar_ndof}")

    support = [
        face for face in boundary
        if face["feature"] == "outer/profile"
        and {"axis": 1, "coordinate_mm": 0} in face["plane_tags"]
    ]
    load = [
        face for face in boundary
        if face["feature"] == "outer/profile"
        and {"axis": 1, "coordinate_mm": 50} in face["plane_tags"]
    ]
    if len(support) != 320 or len(load) != 64:
        raise ValueError(
            f"unexpected h3 support/load face counts: {len(support)}/{len(load)}"
        )

    rust_map, rust_map_sha = base._mapping_hash("rust", mapping, scalar_ndof)
    gismo_map, gismo_map_sha = base._mapping_hash("gismo_expected", mapping, scalar_ndof)
    for cell in cells:
        if len(cell["controls_homogeneous"]) != base.LOCAL_DOF_COUNT:
            raise ValueError(f"bad local Q2 controls in {cell['id']}")
        if len(cell["scalar_dofs"]) != base.LOCAL_DOF_COUNT:
            raise ValueError(f"bad local Q2 DOFs in {cell['id']}")
        if any(point[3] <= 0 for point in cell["controls_homogeneous"]):
            raise ValueError(f"nonpositive rational weight in {cell['id']}")

    return {
        "schema": "fieldcraft_rational_q2_c0_manifest_v1",
        "frozen_protocol_commit": base.FROZEN_PROTOCOL_COMMIT,
        "frozen_input_revision": base.FROZEN_INPUT_REVISION,
        "generator_sha256": _generator_sha(),
        "case": CASE,
        "case_set": base.CASES[CASE]["set"],
        "source": {
            "recipe_path": base.CASES[CASE]["recipe"],
            "recipe_sha256": recipe_sha,
            "model_path": base.CASES[CASE]["model"],
            "model_sha256": model_sha,
            "source_blocks": len(model["blocks"]),
            "source_interfaces": len(model["topology"]["interfaces"]),
        },
        "space": {
            "level": LEVEL,
            "width_per_axis": 1 << LEVEL,
            "degree": list(base.Q2_DEGREE),
            "basis": "rational_tensor_product_bernstein_q2",
            "continuity": "C0",
            "internal_knot_multiplicity": 2,
            "local_control_order": "u-major_v-middle_w-fastest",
            "cell_count": len(cells),
            "scalar_ndof": scalar_ndof,
            "vector_ndof": scalar_ndof * 3,
            "vector_component_order": ["x", "y", "z"],
            "vector_id_rule": "3*scalar_id+component_index",
        },
        "mapping_hashes": {"rust": rust_map_sha, "gismo_expected": gismo_map_sha},
        "implementation_maps": {"rust": rust_map, "gismo_expected": gismo_map},
        "cells": cells,
        "c0_faces": faces,
        "boundary_faces": boundary,
        "frozen_boundary_sets": {
            "support_feature": "outer/profile",
            "support_plane": {"axis": 1, "coordinate_mm": 0},
            "support_faces": [
                {"patch": item["patch"], "side": item["side"]} for item in support
            ],
            "load_feature": "outer/profile",
            "load_plane": {"axis": 1, "coordinate_mm": 50},
            "load_faces": [
                {"patch": item["patch"], "side": item["side"]} for item in load
            ],
        },
    }


def write_h3_inputs(root: Path, output: Path) -> dict[str, Any]:
    output.mkdir(parents=True, exist_ok=True)
    manifest = build_manifest(root)
    manifest_path = output / "fieldcraft_x64_y64_h3.json"
    manifest_bytes = (
        json.dumps(manifest, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
        + b"\n"
    )
    manifest_path.write_bytes(manifest_bytes)
    indexed = {
        "case": CASE,
        "case_set": manifest["case_set"],
        "level": LEVEL,
        "path": manifest_path.name,
        "manifest_sha256": sha256_bytes(manifest_bytes),
        "rust_map_sha256": manifest["mapping_hashes"]["rust"],
        "gismo_expected_map_sha256": manifest["mapping_hashes"]["gismo_expected"],
        "cells": EXPECTED_CELLS,
        "scalar_ndof": EXPECTED_SCALAR_DOFS,
    }
    index = {
        "schema": "fieldcraft_rational_q2_c0_manifest_index_v1",
        "frozen_protocol_commit": base.FROZEN_PROTOCOL_COMMIT,
        "frozen_input_revision": base.FROZEN_INPUT_REVISION,
        "generator_sha256": _generator_sha(),
        "entries": [indexed],
    }
    index_path = output / "index.json"
    index_bytes = (
        json.dumps(index, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
        + b"\n"
    )
    index_path.write_bytes(index_bytes)
    index["index_sha256"] = sha256_bytes(index_bytes)
    return index


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=base.repo_root())
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("tests/references/gismo_elasticity/manifests/h3"),
    )
    args = parser.parse_args(argv)
    output = args.output if args.output.is_absolute() else args.root / args.output
    index = write_h3_inputs(args.root, output)
    print(json.dumps({"index_sha256": index["index_sha256"], "entries": len(index["entries"])}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
