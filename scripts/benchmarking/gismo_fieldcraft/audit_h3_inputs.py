#!/usr/bin/env python3
"""Audit the frozen FieldCraft h3 C0 map and load surfaces before any solve.

This command constructs only G+Smo geometry/basis objects, obtains the actual
``gsDofMapper`` permutation, checks the frozen boundary selectors and computes
the q16 load integral. It never assembles stiffness or invokes a solver.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[3]
REFERENCE = ROOT / "tests/references/gismo_elasticity"
sys.path.insert(0, str(ROOT / "scripts/benchmarking/gismo_fieldcraft"))
sys.path.insert(0, str(REFERENCE))

import audit_boundary_loads as boundary_audit  # noqa: E402
import audit_gismo_mapper  # noqa: E402
import manifest_h3  # noqa: E402
import oracle  # noqa: E402


MANIFEST_REL = Path("tests/references/gismo_elasticity/manifests/h3/fieldcraft_x64_y64_h3.json")
INDEX_REL = Path("tests/references/gismo_elasticity/manifests/h3/index.json")
MAPPER_REL = Path("tests/references/gismo_elasticity/fieldcraft_h3_gismo_mapper_audit.json")
BOUNDARY_REL = Path("tests/references/gismo_elasticity/fieldcraft_h3_boundary_load_audit.json")
LEVEL = 3
CASE = "x64_y64"
EXPECTED = {
    "cells": 5120,
    "interfaces": 14144,
    "boundary_sides": 2432,
    "scalar_dofs": 45951,
    "support_faces": 320,
    "load_faces": 64,
}
EXPECTED_LOAD = boundary_audit.EXPECTED_LOAD
REL_TOL = boundary_audit.REL_TOL


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _read_h3_manifest(root: Path) -> tuple[dict[str, Any], dict[str, Any], str, str]:
    manifest_path = root / MANIFEST_REL
    index_path = root / INDEX_REL
    manifest_bytes = manifest_path.read_bytes()
    index_bytes = index_path.read_bytes()
    manifest = json.loads(manifest_bytes)
    index = json.loads(index_bytes)
    if len(index.get("entries", [])) != 1:
        raise ValueError("h3 index must contain exactly the dedicated x64_y64 entry")
    entry = index["entries"][0]
    if entry.get("path") != manifest_path.name or entry.get("level") != LEVEL or entry.get("case") != CASE:
        raise ValueError("h3 manifest is not the indexed x64_y64 level-3 input")
    manifest_sha = sha256(manifest_bytes)
    if entry.get("manifest_sha256") != manifest_sha:
        raise ValueError("h3 manifest digest differs from its isolated index")
    old_scalar = oracle.EXPECTED_SCALAR_DOFS
    old_interfaces = oracle.EXPECTED_FACE_PAIRS
    oracle.EXPECTED_SCALAR_DOFS = {**old_scalar, LEVEL: EXPECTED["scalar_dofs"]}
    oracle.EXPECTED_FACE_PAIRS = {**old_interfaces, LEVEL: EXPECTED["interfaces"]}
    try:
        checked = oracle.load_manifest(manifest_path, index_path)
    finally:
        oracle.EXPECTED_SCALAR_DOFS = old_scalar
        oracle.EXPECTED_FACE_PAIRS = old_interfaces
    if checked != manifest:
        raise ValueError("independent source oracle returned a different h3 manifest")
    if len(manifest["cells"]) != EXPECTED["cells"]:
        raise ValueError("h3 patch count mismatch")
    if len(manifest["c0_faces"]) != EXPECTED["interfaces"]:
        raise ValueError("h3 C0 interface count mismatch")
    if len(manifest["boundary_faces"]) != EXPECTED["boundary_sides"]:
        raise ValueError("h3 exterior-side count mismatch")
    if manifest["space"]["scalar_ndof"] != EXPECTED["scalar_dofs"]:
        raise ValueError("h3 canonical scalar DOF count mismatch")
    return manifest, index, manifest_sha, sha256(index_bytes)


def _mapper_entry(binary: Path, manifest: dict[str, Any], args: argparse.Namespace) -> tuple[dict[str, Any], dict[str, Any]]:
    build_args = argparse.Namespace(
        binary=binary,
        gismo_source=args.gismo_source,
        gselasticity_source=args.gselasticity_source,
        gismo_build=args.gismo_build,
        gismo_install=args.gismo_install,
    )
    build = audit_gismo_mapper.verify_pinned_build(build_args)
    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = (
        str(args.gismo_install.resolve() / "lib") + os.pathsep + env.get("LD_LIBRARY_PATH", "")
    )
    maps = audit_gismo_mapper.read_native_map(binary, manifest, env)
    return build, maps


def _write_mapper_report(
    root: Path,
    manifest_sha: str,
    index_sha: str,
    build: dict[str, Any],
    maps: dict[str, Any],
) -> dict[str, Any]:
    mapping_payload = {
        "case": CASE,
        "level": LEVEL,
        "manifest_sha256": manifest_sha,
        "component_scalar_maps_identical": maps["component_scalar_maps_identical"],
        "gismo_scalar_to_rust_canonical": maps["gismo_scalar_to_rust_canonical"],
        "gismo_scalar_to_rust_canonical_vector_by_component": maps[
            "gismo_scalar_to_rust_canonical_vector_by_component"
        ],
        "cell_local_to_gismo_scalar": maps["cell_local_to_gismo_scalar"],
    }
    maps["mapping_sha256"] = sha256(audit_gismo_mapper.canonical_json(mapping_payload))
    maps["manifest_sha256"] = manifest_sha
    report = {
        "schema": "fieldcraft_gismo_dof_mapper_audit_v1",
        "qualification": "native_gsDofMapper_h3_pre_run_only_no_assembly_no_solve",
        "frozen_protocol_commit": oracle.PROTOCOL_COMMIT,
        "frozen_input_revision": oracle.INPUT_REVISION,
        "manifest_index_sha256": index_sha,
        "gismo_build": build,
        "vector_rule": "canonical_vector_id=3*canonical_scalar_id+component_xyz; each component uses the actual gsElasticity scalar mapper ordering",
        "entries": {"x64_y64_h3": maps},
        "fieldcraft_mechanics_assembled_or_solved": False,
    }
    output = root / MAPPER_REL
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_bytes(json.dumps(report, sort_keys=True, indent=2).encode("ascii") + b"\n")
    report["_sha256"] = sha256(output.read_bytes())
    return report


def _write_boundary_report(
    root: Path,
    args: argparse.Namespace,
    manifest: dict[str, Any],
    manifest_sha: str,
    index_sha: str,
    mapper_report: dict[str, Any],
) -> dict[str, Any]:
    support = boundary_audit.selector_faces(
        manifest, boundary_audit.SELECTED_FEATURE, boundary_audit.SUPPORT_PLANE
    )
    load = boundary_audit.selector_faces(
        manifest, boundary_audit.SELECTED_FEATURE, boundary_audit.LOAD_PLANE
    )
    for key, selected in (("support_faces", support), ("load_faces", load)):
        if boundary_audit.face_set(selected) != boundary_audit.face_set(
            manifest["frozen_boundary_sets"][key]
        ):
            raise ValueError(f"exact h3 selector differs from its frozen {key}")
    h0 = json.loads((root / "tests/references/gismo_elasticity/manifests/fieldcraft_x64_y64_h0.json").read_bytes())
    for key, selected in (("support_faces", support), ("load_faces", load)):
        expected = boundary_audit.expanded_root_faces(
            h0["frozen_boundary_sets"][key], LEVEL
        )
        if boundary_audit.face_set(selected) != expected:
            raise ValueError(f"h3 selected {key} is not the exact h-level partition")
    external = boundary_audit.face_set([
        {"patch": face["patch"], "side": face["side"]}
        for face in manifest["boundary_faces"]
    ])
    if not boundary_audit.face_set(support) <= external or not boundary_audit.face_set(load) <= external:
        raise ValueError("h3 support/load selectors contain non-exterior faces")
    if len(support) != EXPECTED["support_faces"] or len(load) != EXPECTED["load_faces"]:
        raise ValueError("h3 support/load face counts differ from the frozen expectations")

    entry = mapper_report["entries"]["x64_y64_h3"]
    support_map = boundary_audit.expanded_map_ids(manifest, support, entry)
    load_map = boundary_audit.expanded_map_ids(manifest, load, entry)
    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = (
        str(args.gismo_install.resolve() / "lib") + os.pathsep + env.get("LD_LIBRARY_PATH", "")
    )
    gismo_values = boundary_audit.gismo_integral(
        args.surface_integral_binary.resolve(), manifest, load, env
    )
    scipy_values = boundary_audit.scipy_oracle.integrate_surface_load(
        manifest, load, lambda _point, _normal: boundary_audit.TRACTION_MPA, order=16
    )
    scipy_record = {
        "area_mm2": float(scipy_values.area),
        "resultant_n": scipy_values.resultant.tolist(),
        "moment_n_mm": scipy_values.moment.tolist(),
    }
    errors = {
        "gismo_vs_analytic": {
            "area": boundary_audit.rel_error(gismo_values["area_mm2"], EXPECTED_LOAD["area_mm2"]),
            "resultant": boundary_audit.rel_error(gismo_values["resultant_n"], EXPECTED_LOAD["resultant_n"]),
            "moment": boundary_audit.rel_error(gismo_values["moment_n_mm"], EXPECTED_LOAD["moment_n_mm"]),
        },
        "scipy_vs_analytic": {
            "area": boundary_audit.rel_error(scipy_record["area_mm2"], EXPECTED_LOAD["area_mm2"]),
            "resultant": boundary_audit.rel_error(scipy_record["resultant_n"], EXPECTED_LOAD["resultant_n"]),
            "moment": boundary_audit.rel_error(scipy_record["moment_n_mm"], EXPECTED_LOAD["moment_n_mm"]),
        },
        "gismo_vs_scipy": {
            "area": boundary_audit.rel_error(gismo_values["area_mm2"], scipy_record["area_mm2"]),
            "resultant": boundary_audit.rel_error(gismo_values["resultant_n"], scipy_record["resultant_n"]),
            "moment": boundary_audit.rel_error(gismo_values["moment_n_mm"], scipy_record["moment_n_mm"]),
        },
    }
    if max(value for group in errors.values() for value in group.values()) > REL_TOL:
        raise ValueError(f"h3 q16 surface measure gate failed: {errors}")

    report = {
        "schema": "fieldcraft_rust_gismo_h3_support_load_audit_v1",
        "qualification": "h3_exact_Rust_selector_actual_gsDofMapper_and_Gismo_q16_surface_integral_no_solve",
        "manifest_sha256": manifest_sha,
        "manifest_index_sha256": index_sha,
        "mapper_audit_sha256": mapper_report["_sha256"],
        "gismo_build": mapper_report["gismo_build"],
        "surface_integral_binary_sha256": sha256(
            args.surface_integral_binary.resolve().read_bytes()
        ),
        "topology": {key: len(manifest[field]) for key, field in (
            ("patch_count", "cells"),
            ("interface_count", "c0_faces"),
            ("exterior_side_count", "boundary_faces"),
        )},
        "effective_selector": {
            "feature": boundary_audit.SELECTED_FEATURE,
            "support_plane": boundary_audit.SUPPORT_PLANE,
            "load_plane": boundary_audit.LOAD_PLANE,
            "traction_mpa": boundary_audit.TRACTION_MPA,
        },
        "support": support_map,
        "load": load_map,
        "q16_surface_integral": {
            "rule": "Gauss-Legendre 16x16 per selected boundary span",
            "expected_analytic": EXPECTED_LOAD,
            "scipy_independent": scipy_record,
            "gismo_geometry": gismo_values,
            "relative_errors": errors,
            "tolerance": REL_TOL,
        },
        "fieldcraft_stiffness_assembled_or_solved": False,
    }
    output = root / BOUNDARY_REL
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_bytes(json.dumps(report, sort_keys=True, indent=2).encode("ascii") + b"\n")
    report["_sha256"] = sha256(output.read_bytes())
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--mapper-binary", type=Path, required=True)
    parser.add_argument("--surface-integral-binary", type=Path, required=True)
    parser.add_argument("--gismo-source", type=Path, required=True)
    parser.add_argument("--gselasticity-source", type=Path, required=True)
    parser.add_argument("--gismo-build", type=Path, required=True)
    parser.add_argument("--gismo-install", type=Path, required=True)
    args = parser.parse_args(argv)

    manifest, _index, manifest_sha, index_sha = _read_h3_manifest(args.root)
    build, maps = _mapper_entry(args.mapper_binary.resolve(), manifest, args)
    mapper_report = _write_mapper_report(args.root, manifest_sha, index_sha, build, maps)
    boundary_report = _write_boundary_report(
        args.root, args, manifest, manifest_sha, index_sha, mapper_report
    )
    print(
        f"h3 mapper: patches={maps['patch_count']} interfaces={maps['interface_count']} "
        f"exterior={maps['boundary_side_count']} scalar_dofs={maps['scalar_dof_count']} "
        f"C0_xyz_pairs={maps['c0_component_pair_checks']} "
        f"sha256={mapper_report['_sha256']}"
    )
    print(
        f"h3 boundary: supports={boundary_report['support']['face_count']} "
        f"loads={boundary_report['load']['face_count']} "
        f"area_mm2={boundary_report['q16_surface_integral']['gismo_geometry']['area_mm2']:.15g} "
        f"resultant_n={boundary_report['q16_surface_integral']['gismo_geometry']['resultant_n']} "
        f"sha256={boundary_report['_sha256']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
