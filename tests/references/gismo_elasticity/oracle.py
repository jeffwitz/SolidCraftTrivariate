"""Pre-run reader for the independent SciPy elasticity oracle.

This checkpoint validates only the neutral manifest and its input/mapping hashes.
Assembly, solution, residual, and energy routines are intentionally unavailable
until the preregistered G+Smo and independent-oracle gates are approved.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any


SCHEMA = "fieldcraft_rational_q2_c0_manifest_v1"
INDEX_SCHEMA = "fieldcraft_rational_q2_c0_manifest_index_v1"
PROTOCOL_COMMIT = "17cb84e39a15d44f8fa58e248790ad2de18fdeba"
INPUT_REVISION = "8f9639ebc8ab888918dc3722b052476c25911287"


def sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def canonical_json(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def _read_json(path: Path) -> tuple[dict[str, Any], bytes]:
    data = path.read_bytes()
    value = json.loads(data)
    if not isinstance(value, dict):
        raise ValueError(f"expected JSON object: {path}")
    return value, data


def load_index(path: Path) -> dict[str, Any]:
    index, _ = _read_json(path)
    if index.get("schema") != INDEX_SCHEMA:
        raise ValueError("unexpected manifest index schema")
    if index.get("frozen_protocol_commit") != PROTOCOL_COMMIT:
        raise ValueError("manifest index does not match the frozen protocol commit")
    if index.get("frozen_input_revision") != INPUT_REVISION:
        raise ValueError("manifest index does not match the frozen input revision")
    return index


def load_manifest(path: Path, index_path: Path | None = None) -> dict[str, Any]:
    manifest, file_bytes = _read_json(path)
    if manifest.get("schema") != SCHEMA:
        raise ValueError("unexpected neutral manifest schema")
    if manifest.get("frozen_protocol_commit") != PROTOCOL_COMMIT:
        raise ValueError("manifest does not match the frozen protocol commit")
    if manifest.get("frozen_input_revision") != INPUT_REVISION:
        raise ValueError("manifest does not match the frozen input revision")
    if index_path is not None:
        index = load_index(index_path)
        record = next((entry for entry in index["entries"] if entry["path"] == path.name), None)
        if record is None or record["manifest_sha256"] != sha256_bytes(file_bytes):
            raise ValueError("manifest hash does not match the frozen index")
    _validate_structure(manifest)
    return manifest


def _validate_structure(manifest: dict[str, Any]) -> None:
    space = manifest["space"]
    cells = manifest["cells"]
    if len(cells) != space["cell_count"]:
        raise ValueError("manifest cell count mismatch")
    if len({cell["id"] for cell in cells}) != len(cells):
        raise ValueError("duplicate cell id")
    scalar_ndof = space["scalar_ndof"]
    for cell in cells:
        if len(cell["controls_homogeneous"]) != 27 or len(cell["scalar_dofs"]) != 27:
            raise ValueError(f"invalid local Q2 data for {cell['id']}")
        if any(point[3] <= 0 for point in cell["controls_homogeneous"]):
            raise ValueError(f"nonpositive rational weight for {cell['id']}")
        if any(not 0 <= dof < scalar_ndof for dof in cell["scalar_dofs"]):
            raise ValueError(f"out-of-range canonical scalar id for {cell['id']}")

    expected_by_patch = {cell["id"]: cell["scalar_dofs"] for cell in cells}
    for backend, mapping in manifest["implementation_maps"].items():
        if mapping["scalar_ndof"] != scalar_ndof:
            raise ValueError(f"{backend} scalar count mismatch")
        if mapping["patch_order"] != [cell["id"] for cell in cells]:
            raise ValueError(f"{backend} patch order mismatch")
        if mapping["local_to_global_scalar"] != [expected_by_patch[cell["id"]] for cell in cells]:
            raise ValueError(f"{backend} local-to-canonical map mismatch")
        expected_sha = manifest["mapping_hashes"]["rust" if backend == "rust" else "gismo_expected"]
        if sha256_bytes(canonical_json(mapping)) != expected_sha:
            raise ValueError(f"{backend} mapping SHA mismatch")

    for face in manifest["c0_faces"]:
        first = expected_by_patch[face["first"]["patch"]]
        second = expected_by_patch[face["second"]["patch"]]
        for left_local, right_local in face["local_node_pairs"]:
            if first[left_local] != second[right_local]:
                raise ValueError("C0 face pair does not share a canonical scalar id")
    if not manifest["frozen_boundary_sets"]["support_faces"]:
        raise ValueError("frozen support set is empty")
    if not manifest["frozen_boundary_sets"]["load_faces"]:
        raise ValueError("frozen load set is empty")


def assemble_reference(*_args: Any, **_kwargs: Any) -> None:
    raise RuntimeError("reference assembly is locked until all preregistered pre-run gates are approved")


def solve_reference(*_args: Any, **_kwargs: Any) -> None:
    raise RuntimeError("reference resolution is locked until the frozen protocol authorizes it")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--index", type=Path)
    args = parser.parse_args(argv)
    value = load_manifest(args.manifest, args.index)
    print(
        json.dumps(
            {
                "status": "manifest_valid",
                "case": value["case"],
                "level": value["space"]["level"],
                "cells": value["space"]["cell_count"],
                "scalar_ndof": value["space"]["scalar_ndof"],
                "manifest_sha256": sha256_bytes(args.manifest.read_bytes()),
                "assembly_performed": False,
                "resolution_performed": False,
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
