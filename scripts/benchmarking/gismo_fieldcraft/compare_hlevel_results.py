#!/usr/bin/env python3
"""Post-run comparison for the frozen FieldCraft h1/h2 q16 claim.

This module verifies saved Rust and G+Smo records only. It never assembles or
solves a mechanical system. Frozen geometry, mapper, boundary audit and job
files are hash-pinned to the protocol.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT / "tests/references/gismo_elasticity"
PROTOCOL_SHA256 = "52a536b1a14353499591977d10685d6b760e11d3a9835be2d871be6761bd914d"
PINNED = {
    "index": (BASE / "manifests/index.json", "79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7"),
    "mapper": (BASE / "gismo_mapper_audit.json", "df3476d40cd831c0c5cce032db14d4cfeb20eeb966900e5f3e9b3118d890e59a"),
    "boundary": (BASE / "boundary_load_audit.json", "de2d4f5c66bf734b061230188da6c065c852f7d96de790c6cfb0cecd9a0ff524"),
    "h1_manifest": (BASE / "manifests/fieldcraft_x64_y64_h1.json", "da50b25fd366a2b008b69250a2ea985e95cfc7cfd934dff325b6005d8adbea00"),
    "h2_manifest": (BASE / "manifests/fieldcraft_x64_y64_h2.json", "45b4c801dff61b989699ba33c9dd7b00ae9441189e1f16bb69fe2eda5f625d34"),
    "h1_job": (BASE / "mechanical_jobs/fieldcraft_x64_y64_h1_q16.json", "2e434b15ec0d05e6dbe04df4dd9d77c8059bcd02a4c44931a8f419d3f4bf3776"),
    "h2_job": (BASE / "mechanical_jobs/fieldcraft_x64_y64_h2_q16.json", "8e9bed4d60b71c51ea3de1170f5f85b0655798953e0beec53d9187f2d5de6372"),
}
LIMITS = {
    "load_area_relative": 1e-10,
    "applied_resultant_relative": 1e-8,
    "applied_moment_relative": 1e-8,
    "reduced_residual": 1e-8,
    "force_balance_relative": 1e-6,
    "moment_balance_relative": 1e-8,
    "work_energy_relative": 1e-8,
    "energy_agreement_relative": 2e-8,
    "displacement_coefficients_relative_l2": 2e-8,
}
EXPECTED_RESULTANT = [2000.0, 0.0, 0.0]


class ComparisonError(ValueError):
    """An input cannot be compared under the frozen protocol."""


def _read(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise ComparisonError(f"cannot read JSON {path}: {exc}") from exc
    if not isinstance(value, dict):
        raise ComparisonError(f"{path} must contain a JSON object")
    return value


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _frozen_inputs(level: int) -> dict[str, Any]:
    if level not in (1, 2):
        raise ComparisonError("only frozen h1 and h2 are in scope")
    loaded: dict[str, Any] = {}
    for name in ("index", "mapper", "boundary", f"h{level}_manifest", f"h{level}_job"):
        path, expected_hash = PINNED[name]
        if _sha(path) != expected_hash:
            raise ComparisonError(f"frozen {name} SHA-256 differs from protocol")
        loaded[name] = _read(path)
    manifest = loaded[f"h{level}_manifest"]
    entries = loaded["index"].get("entries")
    entry = next((row for row in entries if isinstance(row, dict)
                  and row.get("case") == "x64_y64" and row.get("level") == level), None) if isinstance(entries, list) else None
    if not isinstance(entry, dict) or entry.get("manifest_sha256") != PINNED[f"h{level}_manifest"][1]:
        raise ComparisonError("manifest index does not identify the frozen level manifest")
    loaded["manifest"] = manifest
    loaded["mapper_entry"] = loaded["mapper"].get("entries", {}).get(f"x64_y64_h{level}")
    loaded["boundary_entry"] = loaded["boundary"].get("entries", {}).get(f"x64_y64_h{level}")
    loaded["job"] = loaded[f"h{level}_job"]
    return loaded


def _numeric(value: Any, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ComparisonError(f"{label} must be numeric")
    result = float(value)
    if not math.isfinite(result):
        raise ComparisonError(f"{label} must be finite")
    return result


def _vector(value: Any, n: int, label: str) -> list[float]:
    if not isinstance(value, list) or len(value) != n:
        raise ComparisonError(f"{label} must contain {n} numbers")
    return [_numeric(x, f"{label}[{i}]") for i, x in enumerate(value)]


def _integer_ids(value: Any, label: str) -> bool:
    return isinstance(value, list) and all(isinstance(item, int) and not isinstance(item, bool) for item in value)


def _rel_scalar(a: float, b: float) -> float:
    return abs(a - b) / max(abs(b), 1.0)


def _rel_vector(actual: list[float], expected: list[float]) -> float:
    numerator = math.sqrt(sum((a - b) ** 2 for a, b in zip(actual, expected, strict=True)))
    denominator = math.sqrt(sum(b * b for b in expected))
    return numerator / max(denominator, 1.0)


def _projective_equal(left: Any, right: Any) -> bool:
    if not isinstance(left, list) or not isinstance(right, list) or len(left) != 4 or len(right) != 4:
        return False
    if any(isinstance(v, bool) or not isinstance(v, int) for v in left + right):
        return False
    if left[3] <= 0 or right[3] <= 0:
        return False
    return all(left[k] * right[3] == right[k] * left[3] for k in range(3))


def _face_pairs(face_rows: Any, label: str) -> list[tuple[str, str]]:
    if not isinstance(face_rows, list):
        raise ComparisonError(f"{label} must be a face array")
    result = []
    for row in face_rows:
        if not isinstance(row, dict) or not isinstance(row.get("patch"), str) or not isinstance(row.get("side"), str):
            raise ComparisonError(f"{label} contains an invalid semantic face identity")
        result.append((row["patch"], row["side"]))
    return sorted(result)


def _rust_faces(record: dict[str, Any], key: str) -> list[tuple[str, str]]:
    groups = record.get(key)
    if not isinstance(groups, list):
        raise ComparisonError(f"rust.{key} must be an array")
    result = []
    for group in groups:
        if not isinstance(group, dict) or not isinstance(group.get("faces"), list):
            raise ComparisonError(f"rust.{key} groups need face arrays")
        for face in group["faces"]:
            if not isinstance(face, list) or len(face) != 2 or not all(isinstance(v, str) for v in face):
                raise ComparisonError(f"rust.{key} contains invalid face identity")
            result.append((face[0], face[1]))
        if key == "supports" and group.get("components") != [0, 1, 2]:
            raise ComparisonError("Rust support must constrain all displacement components")
    return sorted(result)


def _expected_faces(manifest: dict[str, Any], kind: str) -> list[tuple[str, str]]:
    key = f"{kind}_faces"
    rows = manifest.get("frozen_boundary_sets", {}).get(key)
    if not isinstance(rows, list):
        raise ComparisonError(f"manifest frozen_boundary_sets.{key} is missing")
    return sorted((row["patch"], row["side"]) for row in rows)


def _validate_frozen_structures(data: dict[str, Any], level: int) -> None:
    manifest = data["manifest"]
    space = manifest.get("space", {})
    if (manifest.get("schema") != "fieldcraft_rational_q2_c0_manifest_v1"
            or manifest.get("case") != "x64_y64" or space.get("level") != level
            or space.get("degree") != [2, 2, 2] or space.get("continuity") != "C0"):
        raise ComparisonError("manifest is not the frozen x64_y64 Q2 C0 level")
    cells = manifest.get("cells")
    rust_map = manifest.get("implementation_maps", {}).get("rust", {})
    gismo_map = manifest.get("implementation_maps", {}).get("gismo_expected", {})
    if not isinstance(cells, list) or not isinstance(rust_map.get("patch_order"), list):
        raise ComparisonError("manifest is missing cells or implementation maps")
    if len(cells) != space.get("cell_count") or space.get("scalar_ndof") != (975 if level == 1 else 6399):
        raise ComparisonError("manifest count differs from the frozen h-level corpus")
    if rust_map.get("patch_order") != gismo_map.get("patch_order"):
        raise ComparisonError("manifest implementation patch orders differ")
    if rust_map.get("local_to_global_scalar") != gismo_map.get("local_to_global_scalar"):
        raise ComparisonError("manifest canonical local-to-global maps differ between engines")
    mapper = data.get("mapper_entry")
    if not isinstance(mapper, dict):
        raise ComparisonError("frozen G+Smo mapper audit entry is missing")
    expected_counts = {
        "patch_count": len(cells),
        "interface_count": len(manifest.get("c0_faces", [])),
        "boundary_side_count": len(manifest.get("boundary_faces", [])),
        "scalar_dof_count": space["scalar_ndof"],
        "vector_dof_count": 3 * space["scalar_ndof"],
        "c0_component_pair_checks": 3 * sum(len(f["local_node_pairs"]) for f in manifest["c0_faces"]),
    }
    for key, expected in expected_counts.items():
        if mapper.get(key) != expected:
            raise ComparisonError(f"mapper audit {key} differs from manifest-derived count")
    if mapper.get("component_scalar_maps_identical") is not True:
        raise ComparisonError("mapper audit does not certify component map identity")
    audit_rows = mapper.get("cell_local_to_gismo_scalar")
    if not isinstance(audit_rows, list) or len(audit_rows) != len(cells):
        raise ComparisonError("mapper audit local maps do not cover every cell")
    g_expected = dict(zip(gismo_map["patch_order"], gismo_map["local_to_global_scalar"], strict=True))
    permutation = mapper.get("gismo_scalar_to_rust_canonical")
    try:
        perm = [int(x) for x in permutation.split(",")]
    except (AttributeError, ValueError) as exc:
        raise ComparisonError("mapper audit canonical permutation is malformed") from exc
    if sorted(perm) != list(range(space["scalar_ndof"])):
        raise ComparisonError("mapper audit scalar canonical map is not a permutation")
    for cell, row in zip(cells, audit_rows, strict=True):
        try:
            parsed = [int(x) for x in row.split(",")]
        except (AttributeError, ValueError) as exc:
            raise ComparisonError("mapper audit local map has invalid integer encoding") from exc
        if [perm[index] if 0 <= index < len(perm) else -1 for index in parsed] != g_expected.get(cell["id"]):
            raise ComparisonError(f"mapper audit local map differs for {cell['id']}")
    boundary = data.get("boundary_entry")
    if not isinstance(boundary, dict) or boundary.get("manifest_sha256") != PINNED[f"h{level}_manifest"][1]:
        raise ComparisonError("boundary audit does not identify the frozen manifest")
    if boundary.get("patch_count") != len(cells):
        raise ComparisonError("boundary audit patch count differs from manifest")
    if _face_pairs(boundary.get("support", {}).get("faces"), "boundary audit support") != _expected_faces(manifest, "support"):
        raise ComparisonError("boundary audit support identities differ from manifest")
    if _face_pairs(boundary.get("load", {}).get("faces"), "boundary audit load") != _expected_faces(manifest, "load"):
        raise ComparisonError("boundary audit load identities differ from manifest")
    integral = boundary.get("q16_surface_integral", {})
    if integral.get("all_relative_errors_le_1e-10") is not True:
        raise ComparisonError("independent q16 boundary audit did not pass its frozen error check")


def _validate_rust(rust: dict[str, Any], data: dict[str, Any], level: int) -> None:
    manifest = data["manifest"]
    if rust.get("schema") != "solidcraft_mechanical_result_v1":
        raise ComparisonError("Rust result has an unexpected schema")
    job = rust.get("job")
    if not isinstance(job, dict) or job.get("schema") != "solidcraft_mechanical_job_v1" or job.get("order") != 16:
        raise ComparisonError("Rust result does not identify the frozen q16 job")
    if rust.get("scalar_dofs") != manifest["space"]["scalar_ndof"]:
        raise ComparisonError("Rust scalar DOF count differs from the manifest")
    rows = rust.get("analysis_blocks")
    if not isinstance(rows, list) or len(rows) != len(manifest["cells"]):
        raise ComparisonError("Rust analysis block count differs from the manifest")
    expected_rust = dict(zip(manifest["implementation_maps"]["rust"]["patch_order"],
                             manifest["implementation_maps"]["rust"]["local_to_global_scalar"], strict=True))
    expected_cells = {cell["id"]: cell for cell in manifest["cells"]}
    actual: dict[str, list[int]] = {}
    for row in rows:
        if not isinstance(row, dict):
            raise ComparisonError("Rust analysis block must be an object")
        name, dofs, controls = row.get("id"), row.get("dofs"), row.get("controls")
        if not isinstance(name, str) or name in actual or not isinstance(dofs, list) or not isinstance(controls, list):
            raise ComparisonError("Rust analysis blocks need unique IDs and map/control arrays")
        cell = expected_cells.get(name)
        if (cell is None or not _integer_ids(dofs, f"Rust {name} DOFs") or row.get("degrees") != [2, 2, 2]
                or row.get("control_order") != "u-major,v-major,w-fast"
                or dofs != expected_rust[name] or len(controls) != len(cell["controls_homogeneous"])
                or any(not _projective_equal(a, b) for a, b in zip(controls, cell["controls_homogeneous"], strict=True))):
            raise ComparisonError(f"Rust analysis controls or DOF map differ for {name}")
        actual[name] = dofs
    if set(actual) != set(expected_rust):
        raise ComparisonError("Rust analysis block IDs differ from manifest")
    if _rust_faces(rust, "supports") != _expected_faces(manifest, "support"):
        raise ComparisonError("Rust support identities differ from the frozen boundary selection")
    if _rust_faces(rust, "loads") != _expected_faces(manifest, "load"):
        raise ComparisonError("Rust load identities differ from the frozen boundary selection")
    # Every explicit interface must identify the same scalar control on both sides.
    for face in manifest["c0_faces"]:
        a = actual[face["first"]["patch"]]
        b = actual[face["second"]["patch"]]
        for i, j in face["local_node_pairs"]:
            if a[i] != b[j]:
                raise ComparisonError("Rust local maps violate an explicit C0 trace pair")
    _vector(rust.get("displacement_mm_xyz"), 3 * manifest["space"]["scalar_ndof"], "rust.displacement_mm_xyz")


def _validate_gismo(gismo: dict[str, Any], data: dict[str, Any], level: int) -> None:
    manifest, mapper = data["manifest"], data["mapper_entry"]
    ndof = manifest["space"]["scalar_ndof"]
    if (gismo.get("schema") != "gismo_fieldcraft_elasticity_run_v1"
            or gismo.get("case") != "x64_y64" or gismo.get("level") != level
            or gismo.get("quadrature_order_per_direction") != 16
            or gismo.get("status") != "mechanics_solved" or gismo.get("solver_invoked") is not True):
        raise ComparisonError("G+Smo output is not a completed frozen h-level q16 mechanics run")
    if gismo.get("scalar_dofs") != ndof or gismo.get("vector_dofs") != 3 * ndof:
        raise ComparisonError("G+Smo DOF counts differ from the frozen manifest")
    source_hash = gismo.get("input_hashes", {}).get("source-manifest_json")
    if source_hash != PINNED[f"h{level}_manifest"][1]:
        raise ComparisonError("G+Smo result does not identify the frozen manifest")
    expected_geometry = {"patch_count": mapper["patch_count"], "interface_count": mapper["interface_count"],
                         "external_side_count": mapper["boundary_side_count"]}
    if gismo.get("geometry") != expected_geometry:
        raise ComparisonError("G+Smo readback geometry counts differ from mapper audit")
    mapping = gismo.get("mapping", {})
    if (mapping.get("actual_gismo_mapper_verified") is not True
            or mapping.get("canonical_c0_trace_pairs_checked") != mapper["c0_component_pair_checks"] // 3
            or mapping.get("gismo_trace_pairs_equal_for_xyz") != mapper["c0_component_pair_checks"]):
        raise ComparisonError("G+Smo mapper or C0 trace counts differ from the frozen mapper audit")
    expected_g = manifest["implementation_maps"]["gismo_expected"]
    canonical = dict(zip(expected_g["patch_order"], expected_g["local_to_global_scalar"], strict=True))
    actual_rows = gismo.get("canonical_vector_maps_by_patch")
    if not isinstance(actual_rows, list) or len(actual_rows) != len(canonical):
        raise ComparisonError("G+Smo canonical map rows do not cover every manifest patch")
    actual = {}
    for row in actual_rows:
        if not isinstance(row, dict) or not isinstance(row.get("patch"), str) or row["patch"] in actual:
            raise ComparisonError("G+Smo canonical map row is invalid or duplicated")
        actual[row["patch"]] = row.get("local_to_global_interleaved_xyz")
    if set(actual) != set(canonical):
        raise ComparisonError("G+Smo canonical map patch IDs differ from the manifest")
    for patch, scalar_ids in canonical.items():
        expected = [3 * scalar + component for scalar in scalar_ids for component in range(3)]
        if not _integer_ids(actual[patch], f"G+Smo {patch} vector map") or actual[patch] != expected:
            raise ComparisonError(f"G+Smo canonical vector map differs for patch {patch}")
    try:
        gismo_to_canonical = [[int(x) for x in mapper["gismo_scalar_to_rust_canonical"].split(",")]
                              for _ in range(3)]
    except (AttributeError, ValueError) as exc:
        raise ComparisonError("mapper audit canonical permutation is malformed") from exc
    actual_component_maps = gismo.get("gismo_to_canonical_vector_by_component")
    if not isinstance(actual_component_maps, list) or len(actual_component_maps) != 3:
        raise ComparisonError("G+Smo result must report its actual per-component mapper maps")
    for component in range(3):
        expected = [3 * scalar + component for scalar in gismo_to_canonical[component]]
        if not _integer_ids(actual_component_maps[component], f"G+Smo mapper component {component}") or actual_component_maps[component] != expected:
            raise ComparisonError(f"G+Smo mapper component {component} differs from independent mapper audit")
    # C0 trace equality is checked on the actual emitted canonical maps as well.
    for face in manifest["c0_faces"]:
        a, b = actual[face["first"]["patch"]], actual[face["second"]["patch"]]
        for i, j in face["local_node_pairs"]:
            for component in range(3):
                if a[3 * i + component] != b[3 * j + component]:
                    raise ComparisonError("G+Smo canonical local maps violate a C0 trace pair")
    boundary = gismo.get("boundary", {})
    for kind in ("load", "support"):
        group = boundary.get(kind, {})
        expected_faces = _expected_faces(manifest, kind)
        if (group.get("identities_verified") is not True
                or group.get("face_count") != len(expected_faces)
                or _face_pairs(group.get("faces"), f"gismo {kind}") != expected_faces):
            raise ComparisonError(f"G+Smo {kind} identities differ from the frozen manifest")
    _vector(gismo.get("canonical_displacement_xyz_interleaved"), 3 * ndof, "gismo.canonical_displacement_xyz_interleaved")


def _gate(report: dict[str, Any], name: str, value: float, limit: float) -> None:
    passed = math.isfinite(value) and value <= limit
    report["gates"][name] = {"value": value, "limit": limit, "passed": passed}
    if not passed:
        report["failures"].append(f"{name} exceeded its frozen limit")


def compare_records(level: int, rust: dict[str, Any], gismo: dict[str, Any]) -> dict[str, Any]:
    data = _frozen_inputs(level)
    _validate_frozen_structures(data, level)
    _validate_rust(rust, data, level)
    _validate_gismo(gismo, data, level)
    report: dict[str, Any] = {"level": level, "protocol_sha256": PROTOCOL_SHA256,
                              "status": "passed", "gates": {}, "failures": []}
    audit = data["boundary_entry"]["q16_surface_integral"]
    expected = audit["expected"]
    rust_load = rust["loads"][0]
    rust_area = _numeric(rust_load.get("area_mm2"), "rust load area")
    gismo_area = _numeric(gismo["boundary"]["load"].get("area_mm2"), "gismo load area")
    area = _numeric(expected["area_mm2"], "audited load area")
    _gate(report, "rust_load_area_relative", _rel_scalar(rust_area, area), LIMITS["load_area_relative"])
    _gate(report, "gismo_load_area_relative", _rel_scalar(gismo_area, area), LIMITS["load_area_relative"])
    for engine, resultant, moment in (
        ("rust", rust.get("applied_resultant_n"), rust.get("applied_moment_n_mm")),
        ("gismo", gismo.get("applied_resultant_n"), gismo.get("applied_moment_n_mm")),
    ):
        got_r = _vector(resultant, 3, f"{engine}.applied_resultant_n")
        got_m = _vector(moment, 3, f"{engine}.applied_moment_n_mm")
        audit_r = _vector(expected["resultant_n"], 3, "audit.resultant_n")
        audit_m = _vector(expected["moment_n_mm"], 3, "audit.moment_n_mm")
        _gate(report, f"{engine}_resultant_vs_audit_relative", _rel_vector(got_r, audit_r), LIMITS["applied_resultant_relative"])
        _gate(report, f"{engine}_resultant_vs_target_relative", _rel_vector(got_r, EXPECTED_RESULTANT), LIMITS["applied_resultant_relative"])
        _gate(report, f"{engine}_moment_vs_audit_relative", _rel_vector(got_m, audit_m), LIMITS["applied_moment_relative"])
    for engine, record, fields in (
        ("rust", rust, ("relative_residual", "relative_force_balance", "relative_moment_balance", "relative_work_energy_error")),
        ("gismo", gismo, ("reduced_residual_ratio", "force_balance_relative_error", "moment_balance_relative_error", "work_balance_relative_error")),
    ):
        names = ("reduced_residual", "force_balance_relative", "moment_balance_relative", "work_energy_relative")
        for name, field in zip(names, fields, strict=True):
            _gate(report, f"{engine}_{name}", _numeric(record.get(field), f"{engine}.{field}"), LIMITS[name])
    rust_energy = _numeric(rust.get("strain_energy_n_mm"), "rust.strain_energy_n_mm")
    gismo_energy = _numeric(gismo.get("strain_energy_n_mm"), "gismo.strain_energy_n_mm")
    rust_work = _numeric(rust.get("external_work_n_mm"), "rust.external_work_n_mm")
    gismo_work = _numeric(gismo.get("compliance_n_mm"), "gismo.compliance_n_mm")
    _gate(report, "rust_recomputed_work_energy_relative",
          abs(rust_work - 2.0 * rust_energy) / max(abs(rust_work), abs(2.0 * rust_energy), 1.0),
          LIMITS["work_energy_relative"])
    _gate(report, "gismo_recomputed_work_energy_relative",
          abs(gismo_work - 2.0 * gismo_energy) / max(abs(gismo_work), abs(2.0 * gismo_energy), 1.0),
          LIMITS["work_energy_relative"])
    _gate(report, "energy_agreement_relative", _rel_scalar(gismo_energy, rust_energy), LIMITS["energy_agreement_relative"])
    u_rust = _vector(rust["displacement_mm_xyz"], len(rust["displacement_mm_xyz"]), "rust displacement")
    u_gismo = _vector(gismo["canonical_displacement_xyz_interleaved"], len(u_rust), "gismo displacement")
    norm = math.sqrt(sum(x * x for x in u_rust))
    diff = math.sqrt(sum((a - b) ** 2 for a, b in zip(u_rust, u_gismo, strict=True)))
    coeff_error = diff / norm if norm else (0.0 if diff == 0.0 else math.inf)
    _gate(report, "displacement_coefficients_relative_l2", coeff_error, LIMITS["displacement_coefficients_relative_l2"])
    if report["failures"]:
        report["status"] = "failed"
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, choices=(1, 2), required=True)
    parser.add_argument("--rust-result", type=Path, required=True)
    parser.add_argument("--gismo-result", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        report = compare_records(args.level, _read(args.rust_result), _read(args.gismo_result))
    except ComparisonError as exc:
        report = {"level": args.level, "protocol_sha256": PROTOCOL_SHA256, "status": "refused",
                  "gates": {}, "failures": [str(exc)]}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"status": report["status"], "output": str(args.output), "failures": report["failures"]}))
    return 0 if report["status"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
