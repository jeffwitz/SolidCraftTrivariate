#!/usr/bin/env python3
"""Audit frozen support/load selections and q16 surface integrals, without solving."""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tests/references/gismo_elasticity"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import audit_gismo_mapper  # noqa: E402
import oracle  # noqa: E402
import scipy_oracle  # noqa: E402


PROTOCOL_COMMIT = "17cb84e39a15d44f8fa58e248790ad2de18fdeba"
INPUT_REVISION = "8f9639ebc8ab888918dc3722b052476c25911287"
MANIFEST_INDEX_SHA256 = "79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7"
MAPPER_AUDIT_SHA256 = "df3476d40cd831c0c5cce032db14d4cfeb20eeb966900e5f3e9b3118d890e59a"
JOB_SHA256 = "880fc30e248a832fdc7084dbec4353e262e2e4d5e839fc9e5625de37de72b295"
SELECTED_FEATURE = "outer/profile"
SUPPORT_PLANE = {"axis": 1, "coordinate_mm": 0}
LOAD_PLANE = {"axis": 1, "coordinate_mm": 50}
TRACTION_MPA = [6.25, 0.0, 0.0]
EXPECTED_LOAD = {
    "area_mm2": 320.0,
    "resultant_n": [2000.0, 0.0, 0.0],
    "moment_n_mm": [0.0, 40000.0, -100000.0],
}
REL_TOL = 1.0e-10


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_json(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def ints(value: str) -> list[int]:
    if not value:
        return []
    return [int(part) for part in value.split(",")]


def side_info(side: str) -> tuple[int, bool]:
    if len(side) != 2 or side[0] not in "uvw" or side[1] not in "01":
        raise ValueError(f"invalid manifest boundary side {side!r}")
    return "uvw".index(side[0]), side[1] == "1"


def local_face_nodes(axis: int, upper: bool) -> list[int]:
    return [
        local
        for local in range(27)
        if [local // 9, (local // 3) % 3, local % 3][axis] == 2 * int(upper)
    ]


def cell_id(root: str, index: tuple[int, int, int], level: int) -> str:
    path = [
        [((index[axis] >> (level - depth - 1)) & 1) for axis in range(3)]
        for depth in range(level)
    ]
    return root if not path else f"{root}/" + "/".join("".join(map(str, bits)) for bits in path)


def expanded_root_faces(base_faces: list[dict[str, str]], level: int) -> set[tuple[str, str]]:
    width = 1 << level
    expected: set[tuple[str, str]] = set()
    for face in base_faces:
        axis, upper = side_info(face["side"])
        free = [coordinate for coordinate in range(3) if coordinate != axis]
        for first, second in itertools.product(range(width), repeat=2):
            index = [0, 0, 0]
            index[axis] = width - 1 if upper else 0
            index[free[0]], index[free[1]] = first, second
            expected.add((cell_id(face["patch"], tuple(index), level), face["side"]))
    return expected


def selector_faces(
    manifest: dict[str, Any], feature: str, plane: dict[str, int]
) -> list[dict[str, str]]:
    """Reproduce mechanical_job::select over exact Q2 homogeneous face controls."""
    cells = {cell["id"]: cell for cell in manifest["cells"]}
    selected: list[dict[str, str]] = []
    plane_tag = {"axis": plane["axis"], "coordinate_mm": plane["coordinate_mm"]}
    for face in manifest["boundary_faces"]:
        axis, upper = side_info(face["side"])
        controls = cells[face["patch"]]["controls_homogeneous"]
        local_nodes = local_face_nodes(axis, upper)
        exactly_on_plane = all(
            controls[local][3] * plane["coordinate_mm"] == controls[local][plane["axis"]]
            for local in local_nodes
        )
        metadata_on_plane = plane_tag in face["plane_tags"]
        if exactly_on_plane != metadata_on_plane:
            raise ValueError(f"plane tag disagrees with homogeneous Q2 face: {face['patch']}:{face['side']}")
        if face["feature"] == feature and exactly_on_plane:
            selected.append({"patch": face["patch"], "side": face["side"]})
    return selected


def face_set(records: list[dict[str, str]]) -> set[tuple[str, str]]:
    return {(record["patch"], record["side"]) for record in records}


def expanded_map_ids(
    manifest: dict[str, Any],
    records: list[dict[str, str]],
    gismo_entry: dict[str, Any],
) -> dict[str, Any]:
    cells = manifest["cells"]
    cell_index = {cell["id"]: ordinal for ordinal, cell in enumerate(cells)}
    gismo_local = [ints(row) for row in gismo_entry["cell_local_to_gismo_scalar"]]
    gismo_to_rust = ints(gismo_entry["gismo_scalar_to_rust_canonical"])
    gismo_vector = [ints(row) for row in gismo_entry["gismo_scalar_to_rust_canonical_vector_by_component"]]
    if len(gismo_local) != len(cells):
        raise ValueError("G+Smo local mapper cell count differs from the frozen manifest")

    rust_scalar: set[int] = set()
    gismo_native_scalar: set[int] = set()
    rust_vector: set[int] = set()
    gismo_canonical_vector: set[int] = set()
    for face in records:
        patch = cell_index[face["patch"]]
        axis, upper = side_info(face["side"])
        for local in local_face_nodes(axis, upper):
            scalar = int(cells[patch]["scalar_dofs"][local])
            native = gismo_local[patch][local]
            if gismo_to_rust[native] != scalar:
                raise ValueError(f"selected boundary ID fails G+Smo permutation: {face['patch']}:{face['side']}")
            rust_scalar.add(scalar)
            gismo_native_scalar.add(native)
            for component in range(3):
                vector_id = 3 * scalar + component
                mapped_vector = gismo_vector[component][native]
                if mapped_vector != vector_id:
                    raise ValueError("selected boundary vector ID differs after G+Smo permutation")
                rust_vector.add(vector_id)
                gismo_canonical_vector.add(mapped_vector)
    if rust_scalar != {gismo_to_rust[value] for value in gismo_native_scalar}:
        raise ValueError("Rust and G+Smo selected scalar support/load sets differ")
    if rust_vector != gismo_canonical_vector:
        raise ValueError("Rust and G+Smo selected vector support/load sets differ")
    return {
        "face_count": len(records),
        "faces": records,
        "scalar_dof_count": len(rust_scalar),
        "vector_dof_count": len(rust_vector),
        "rust_scalar_ids_sha256": sha256(canonical_json(sorted(rust_scalar))),
        "gismo_native_scalar_ids_sha256": sha256(canonical_json(sorted(gismo_native_scalar))),
        "canonical_vector_ids_sha256": sha256(canonical_json(sorted(rust_vector))),
        "rust_gismo_scalar_sets_equal": True,
        "rust_gismo_vector_sets_equal": True,
    }


def rel_error(actual: list[float] | float, expected: list[float] | float) -> float:
    import numpy as np

    a = np.asarray(actual, dtype=float)
    b = np.asarray(expected, dtype=float)
    return float(np.max(np.abs(a - b)) / max(1.0, float(np.max(np.abs(b)))))


def gismo_integral(
    binary: Path, manifest: dict[str, Any], faces: list[dict[str, str]], env: dict[str, str]
) -> dict[str, Any]:
    cell_index = {cell["id"]: ordinal for ordinal, cell in enumerate(manifest["cells"])}
    with tempfile.TemporaryDirectory(prefix="fieldcraft-load-audit-") as temp_name:
        temp = Path(temp_name)
        geometry_path = temp / "geometry.xml"
        faces_path = temp / "load-faces.tsv"
        audit_gismo_mapper.write_geometry(manifest, geometry_path)
        lines = []
        for face in faces:
            axis, upper = side_info(face["side"])
            lines.append(f"L {cell_index[face['patch']]} {axis} {int(upper)}")
        faces_path.write_text("\n".join(lines) + "\n", encoding="ascii")
        output = subprocess.check_output(
            [str(binary), str(geometry_path), str(faces_path)], text=True, env=env
        )
    rows = [line.split() for line in output.splitlines()]
    header = next(row for row in rows if row[0] == "H")
    result = next(row for row in rows if row[0] == "R")
    if int(header[1]) != len(manifest["cells"]) or int(header[2]) != len(faces):
        raise ValueError("G+Smo integral input counts differ from the selected manifest")
    values = list(map(float, result[1:]))
    if len(values) != 7:
        raise ValueError("G+Smo surface integral output is incomplete")
    return {
        "area_mm2": values[0],
        "resultant_n": values[1:4],
        "moment_n_mm": values[4:7],
    }


def rust_source_hashes() -> dict[str, str]:
    paths = ["src/mechanical_job.rs", "src/boundary_traction.rs"]
    result = {}
    for relative in paths:
        current = (ROOT / relative).read_bytes()
        frozen = subprocess.check_output(
            ["git", "-C", str(ROOT), "show", f"{INPUT_REVISION}:{relative}"]
        )
        if current != frozen:
            raise ValueError(f"{relative} differs from the frozen Rust source revision")
        result[relative] = sha256(current)
    return result


def validate_job_fixture() -> dict[str, Any]:
    path = ROOT / "tests/references/mechanical_jobs/fieldcraft_bracket_hex_pa5.json"
    payload = path.read_bytes()
    if sha256(payload) != JOB_SHA256:
        raise ValueError("historical job fixture SHA differs from protocol")
    job = json.loads(payload)
    if job["supports"][0]["select"] != {
        "feature": "outer/outline",
        "plane": SUPPORT_PLANE,
    }:
        raise ValueError("historical support fixture differs from frozen source record")
    if job["loads"][0]["select"] != {
        "feature": "outer/outline",
        "plane": LOAD_PLANE,
    } or job["loads"][0]["vector_mpa"] != TRACTION_MPA:
        raise ValueError("historical load fixture differs from frozen source record")
    return {
        "sha256": JOB_SHA256,
        "source_feature": "outer/outline",
        "effective_protocol_feature": SELECTED_FEATURE,
        "source_order": job["order"],
        "effective_surface_order": 16,
        "support_plane": SUPPORT_PLANE,
        "load_plane": LOAD_PLANE,
        "traction_mpa": TRACTION_MPA,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--gismo-source", type=Path, required=True)
    parser.add_argument("--gselasticity-source", type=Path, required=True)
    parser.add_argument("--gismo-build", type=Path, required=True)
    parser.add_argument("--gismo-install", type=Path, required=True)
    parser.add_argument(
        "--manifest-dir", type=Path,
        default=Path("tests/references/gismo_elasticity/manifests"),
    )
    parser.add_argument(
        "--mapper-audit", type=Path,
        default=Path("tests/references/gismo_elasticity/gismo_mapper_audit.json"),
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    manifest_dir = args.manifest_dir if args.manifest_dir.is_absolute() else ROOT / args.manifest_dir
    mapper_path = args.mapper_audit if args.mapper_audit.is_absolute() else ROOT / args.mapper_audit
    index_path = manifest_dir / "index.json"
    index_bytes = index_path.read_bytes()
    if sha256(index_bytes) != MANIFEST_INDEX_SHA256:
        raise SystemExit("frozen manifest index SHA differs from protocol")
    mapper_bytes = mapper_path.read_bytes()
    if sha256(mapper_bytes) != MAPPER_AUDIT_SHA256:
        raise SystemExit("native G+Smo mapper artifact differs from its committed audit")
    mapper_report = json.loads(mapper_bytes)
    if not mapper_report["qualification"].startswith("native_gsDofMapper_pre_run_only"):
        raise SystemExit("unexpected G+Smo mapper report qualification")

    build_args = argparse.Namespace(
        binary=args.binary,
        gismo_source=args.gismo_source,
        gselasticity_source=args.gselasticity_source,
        gismo_build=args.gismo_build,
        gismo_install=args.gismo_install,
    )
    build = audit_gismo_mapper.verify_pinned_build(build_args)
    build["surface_integral_binary_sha256"] = build.pop("mapper_binary_sha256")
    mapper_build = mapper_report["gismo_build"]
    for key in ("gismo_source_sha", "gselasticity_source_sha", "gismo_version", "configuration"):
        if build[key] != mapper_build[key]:
            raise SystemExit(f"surface audit and mapper audit use different pinned build setting: {key}")

    source_hashes = rust_source_hashes()
    job_spec = validate_job_fixture()
    scipy_environment = scipy_oracle.verify_environment()
    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = (
        str(args.gismo_install.resolve() / "lib") + os.pathsep + env.get("LD_LIBRARY_PATH", "")
    )
    index = json.loads(index_bytes)
    entries: dict[str, Any] = {}
    expected_levels = {0: 10, 1: 80, 2: 640}
    for indexed in index["entries"]:
        path = manifest_dir / indexed["path"]
        manifest_bytes = path.read_bytes()
        if sha256(manifest_bytes) != indexed["manifest_sha256"]:
            raise SystemExit(f"manifest SHA mismatch: {path.name}")
        manifest = oracle.load_manifest(path, index_path)
        case_level = f"{indexed['case']}_h{indexed['level']}"
        if len(manifest["cells"]) != expected_levels[indexed["level"]]:
            raise ValueError(f"unexpected cell count for {case_level}")
        mapper_entry = mapper_report["entries"][case_level]
        if mapper_entry["manifest_sha256"] != indexed["manifest_sha256"]:
            raise ValueError(f"native mapper audit uses a different manifest: {case_level}")

        support = selector_faces(manifest, SELECTED_FEATURE, SUPPORT_PLANE)
        load = selector_faces(manifest, SELECTED_FEATURE, LOAD_PLANE)
        for key, selected in (("support_faces", support), ("load_faces", load)):
            if face_set(selected) != face_set(manifest["frozen_boundary_sets"][key]):
                raise ValueError(f"Rust selector does not match frozen {key} for {case_level}")
        base_h0 = oracle.load_manifest(
            manifest_dir / f"fieldcraft_{indexed['case']}_h0.json", index_path
        )
        for key, selected in (("support_faces", support), ("load_faces", load)):
            expanded = expanded_root_faces(base_h0["frozen_boundary_sets"][key], indexed["level"])
            if face_set(selected) != expanded:
                raise ValueError(f"refined face selection is not the exact h-level partition for {case_level}/{key}")
        external = face_set([
            {"patch": face["patch"], "side": face["side"]}
            for face in manifest["boundary_faces"]
        ])
        if not face_set(support) <= external or not face_set(load) <= external:
            raise ValueError(f"support/load selection contains non-exterior faces: {case_level}")

        support_map = expanded_map_ids(manifest, support, mapper_entry)
        load_map = expanded_map_ids(manifest, load, mapper_entry)
        scipy_load = scipy_oracle.integrate_surface_load(
            manifest,
            load,
            lambda _point, _normal: TRACTION_MPA,
            order=16,
        )
        scipy_values = {
            "area_mm2": float(scipy_load.area),
            "resultant_n": scipy_load.resultant.tolist(),
            "moment_n_mm": scipy_load.moment.tolist(),
        }
        gismo_values = gismo_integral(args.binary.resolve(), manifest, load, env)
        scipy_vs_expected = {
            "area_relative_error": rel_error(scipy_values["area_mm2"], EXPECTED_LOAD["area_mm2"]),
            "resultant_relative_error": rel_error(scipy_values["resultant_n"], EXPECTED_LOAD["resultant_n"]),
            "moment_relative_error": rel_error(scipy_values["moment_n_mm"], EXPECTED_LOAD["moment_n_mm"]),
        }
        gismo_vs_expected = {
            "area_relative_error": rel_error(gismo_values["area_mm2"], EXPECTED_LOAD["area_mm2"]),
            "resultant_relative_error": rel_error(gismo_values["resultant_n"], EXPECTED_LOAD["resultant_n"]),
            "moment_relative_error": rel_error(gismo_values["moment_n_mm"], EXPECTED_LOAD["moment_n_mm"]),
        }
        gismo_vs_scipy = {
            "area_relative_error": rel_error(gismo_values["area_mm2"], scipy_values["area_mm2"]),
            "resultant_relative_error": rel_error(gismo_values["resultant_n"], scipy_values["resultant_n"]),
            "moment_relative_error": rel_error(gismo_values["moment_n_mm"], scipy_values["moment_n_mm"]),
        }
        errors = [*scipy_vs_expected.values(), *gismo_vs_expected.values(), *gismo_vs_scipy.values()]
        if max(errors) > REL_TOL:
            raise ValueError(f"q16 area/resultant/moment gate failed for {case_level}: {errors}")

        entries[case_level] = {
            "manifest_sha256": indexed["manifest_sha256"],
            "patch_count": len(manifest["cells"]),
            "support": support_map,
            "load": load_map,
            "q16_surface_integral": {
                "rule": "Gauss-Legendre 16x16 per selected boundary span",
                "traction_mpa": TRACTION_MPA,
                "expected": EXPECTED_LOAD,
                "scipy_independent": scipy_values,
                "gismo_geometry": gismo_values,
                "relative_errors": {
                    "scipy_vs_expected": scipy_vs_expected,
                    "gismo_vs_expected": gismo_vs_expected,
                    "gismo_vs_scipy": gismo_vs_scipy,
                },
                "all_relative_errors_le_1e-10": True,
            },
        }
        print(
            f"{case_level}: support_faces={support_map['face_count']} "
            f"load_faces={load_map['face_count']} area={gismo_values['area_mm2']:.15g} "
            f"resultant_x={gismo_values['resultant_n'][0]:.15g} "
            f"moment={gismo_values['moment_n_mm']}"
        )

    if len(entries) != 15:
        raise SystemExit(f"expected 15 support/load audits, got {len(entries)}")
    report = {
        "schema": "fieldcraft_rust_gismo_support_load_audit_v1",
        "qualification": "neutral_Rust_selector_and_native_Gismo_geometry_q16; no stiffness_assembly_no_solve",
        "frozen_protocol_commit": PROTOCOL_COMMIT,
        "frozen_input_revision": INPUT_REVISION,
        "manifest_index_sha256": MANIFEST_INDEX_SHA256,
        "mapper_audit_sha256": MAPPER_AUDIT_SHA256,
        "rust_source_sha256": source_hashes,
        "historical_job_fixture": job_spec,
        "effective_selector": {
            "feature": SELECTED_FEATURE,
            "support_plane": SUPPORT_PLANE,
            "load_plane": LOAD_PLANE,
            "traction_mpa": TRACTION_MPA,
        },
        "scipy_environment": scipy_environment,
        "gismo_build": build,
        "expected_q16_load_integral": EXPECTED_LOAD,
        "relative_tolerance": REL_TOL,
        "entries": entries,
        "fieldcraft_stiffness_assembled_or_solved": False,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(json.dumps(report, sort_keys=True, indent=2).encode("ascii") + b"\n")
    print(f"wrote {args.output} sha256={sha256(args.output.read_bytes())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
