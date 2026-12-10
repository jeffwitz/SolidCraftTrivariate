#!/usr/bin/env python3
"""Run the explicitly authorized frozen Rust FieldCraft h0 assembly and solve.

The general ``solidcraft-trivariate solve-job`` CLI remains ungated. This
wrapper admits only the frozen x64_y64 h0 manifest/job, q16 or q32, and the
exact assembly and solve-job argv pinned in the committed authorization
record. Each command array is the complete child-process argv after the
environment wrapper, including the canonical executable path. The wrapper
preserves the Rust assembly's unsolved K/F JSON alongside the separate
solve-job result.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[3]
GATE_SCRIPT_DIR = ROOT / "scripts/benchmarking/gismo_fieldcraft"
if str(GATE_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(GATE_SCRIPT_DIR))

import run_scipy_h0_reference as gate  # noqa: E402


MECHANICAL_JOB_SHA256 = "880fc30e248a832fdc7084dbec4353e262e2e4d5e839fc9e5625de37de72b295"
FROZEN_JOB_ORDER = 8
REQUIRED_THREAD_CONTROLS = {
    "OMP_NUM_THREADS": "1",
    "OMP_DYNAMIC": "FALSE",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
}


class RustH0AuthorizationError(RuntimeError):
    """The frozen pilot prerequisites do not authorize a Rust solve-job."""


@dataclass(frozen=True)
class FrozenRustPilot:
    root: Path
    quadrature_order: int
    assembly_path: Path
    result_path: Path
    job_path: Path
    job_bytes: bytes
    model_path: Path
    manifest_sha256: str
    sequence_sha256: str


@dataclass(frozen=True)
class AuthorizedRustPilot:
    frozen: FrozenRustPilot
    authorization: dict[str, Any]
    authorization_bytes: bytes
    current_hashes: dict[str, str]
    current_binaries: dict[str, str]
    assembly_command: list[str]
    command: list[str]


def _read_frozen_sources(root: Path, manifest: dict[str, Any]) -> tuple[Path, Path, bytes]:
    model_path = root / gate.SOURCE_MODEL_RELATIVE
    recipe_path = root / gate.SOURCE_RECIPE_RELATIVE
    source = manifest.get("source", {})
    if (
        source.get("model_path") != gate.SOURCE_MODEL_RELATIVE.as_posix()
        or source.get("recipe_path") != gate.SOURCE_RECIPE_RELATIVE.as_posix()
        or source.get("model_sha256") != gate.sha256(model_path.read_bytes())
        or source.get("recipe_sha256") != gate.sha256(recipe_path.read_bytes())
    ):
        raise RustH0AuthorizationError("frozen manifest does not identify the tracked FieldCraft model and recipe")
    job_path = root / gate.MECHANICAL_JOB_RELATIVE
    job_bytes = job_path.read_bytes()
    if gate.sha256(job_bytes) != MECHANICAL_JOB_SHA256:
        raise RustH0AuthorizationError("mechanical job fixture differs from the frozen h0 job")
    job = gate._read_json_bytes(job_bytes, "frozen FieldCraft mechanical job")
    if (
        job.get("schema") != "solidcraft_mechanical_job_v1"
        or job.get("order") != FROZEN_JOB_ORDER
        or job.get("plan", {}).get("max_depth") != 0
        or job.get("plan", {}).get("steps") != []
    ):
        raise RustH0AuthorizationError("mechanical job is not the frozen empty-plan h0 fixture")
    return model_path.resolve(), recipe_path.resolve(), job_bytes


def _selector_context(root: Path) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    audit_path = root / gate.BOUNDARY_AUDIT_RELATIVE
    audit_bytes = audit_path.read_bytes()
    if gate.sha256(audit_bytes) != gate.BOUNDARY_AUDIT_SHA256:
        raise RustH0AuthorizationError("boundary-load audit differs from the frozen selector evidence")
    audit = gate._read_json_bytes(audit_bytes, "boundary-load audit")
    manifest_path = root / gate.MANIFEST_RELATIVE
    manifest_bytes = manifest_path.read_bytes()
    if gate.sha256(manifest_bytes) != gate.MANIFEST_SHA256:
        raise RustH0AuthorizationError("selector manifest differs from the frozen h0 manifest")
    manifest = gate._read_json_bytes(manifest_bytes, "selector manifest")
    model_path = root / gate.SOURCE_MODEL_RELATIVE
    model_bytes = model_path.read_bytes()
    source = manifest.get("source", {})
    if (
        source.get("model_path") != gate.SOURCE_MODEL_RELATIVE.as_posix()
        or source.get("model_sha256") != gate.sha256(model_bytes)
    ):
        raise RustH0AuthorizationError("selector model differs from its frozen manifest digest")
    model = gate._read_json_bytes(model_bytes, "selector model")
    if (
        audit.get("schema") != "fieldcraft_rust_gismo_support_load_audit_v1"
        or audit.get("frozen_protocol_commit") != gate.PROTOCOL_COMMIT
        or audit.get("frozen_input_revision") != gate.INPUT_REVISION
        or audit.get("manifest_index_sha256") != gate.MANIFEST_INDEX_SHA256
        or audit.get("mapper_audit_sha256") != gate.MAPPER_AUDIT_SHA256
    ):
        raise RustH0AuthorizationError("boundary-load audit provenance differs from the frozen h0 inputs")
    return audit, manifest, model


def _audited_feature(
    audit: dict[str, Any], manifest: dict[str, Any], model: dict[str, Any], kind: str,
) -> tuple[str, set[tuple[str, str]], dict[str, Any], dict[str, Any]]:
    historical = audit.get("historical_job_fixture", {})
    effective = audit.get("effective_selector", {})
    if (
        historical.get("sha256") != MECHANICAL_JOB_SHA256
        or historical.get("source_order") != FROZEN_JOB_ORDER
        or historical.get("effective_protocol_feature") != effective.get("feature")
    ):
        raise RustH0AuthorizationError("boundary audit does not map the frozen mechanical job")
    plane = historical.get(f"{kind}_plane")
    if plane is None or plane != effective.get(f"{kind}_plane"):
        raise RustH0AuthorizationError(f"boundary audit {kind} plane does not match the effective selector")
    entry = audit.get("entries", {}).get("x64_y64_h0", {})
    if entry.get("manifest_sha256") != gate.MANIFEST_SHA256:
        raise RustH0AuthorizationError("boundary audit is for a different h0 manifest")
    audited = entry.get(kind, {})
    faces = audited.get("faces")
    if not isinstance(faces, list) or not faces or audited.get("face_count") != len(faces):
        raise RustH0AuthorizationError(f"boundary audit {kind} face identities are incomplete")
    identities = {(face.get("patch"), face.get("side")) for face in faces}
    if len(identities) != len(faces) or any(not all(identity) for identity in identities):
        raise RustH0AuthorizationError(f"boundary audit {kind} face identities are ambiguous")
    feature = historical.get("effective_protocol_feature")
    design_faces = model.get("design_faces", [])
    model_features: dict[tuple[str, str], str] = {}
    for face in design_faces:
        identity = (face.get("block"), face.get("side"))
        if identity in model_features:
            raise RustH0AuthorizationError("source model repeats a design-face identity")
        model_features[identity] = face.get("feature")
    if any(model_features.get(identity) != feature for identity in identities):
        raise RustH0AuthorizationError(f"source model does not resolve every audited {kind} face")
    manifest_faces = {
        (face.get("patch"), face.get("side"))
        for face in manifest.get("boundary_faces", [])
        if face.get("feature") == feature and plane in face.get("plane_tags", [])
    }
    if identities != manifest_faces:
        raise RustH0AuthorizationError(f"manifest and boundary audit disagree on {kind} faces")
    return feature, identities, historical, effective


def _job_bytes_at_order(
    job_bytes: bytes, quadrature_order: int, *, root: Path | None = None,
) -> bytes:
    if quadrature_order not in gate.ALLOWED_QUADRATURE_ORDERS:
        raise RustH0AuthorizationError("only frozen q16 and q32 jobs are admitted")
    original = gate._read_json_bytes(job_bytes, "frozen mechanical job")
    if original.get("order") != FROZEN_JOB_ORDER:
        raise RustH0AuthorizationError("frozen mechanical job order changed")
    context_root = root or ROOT
    audit, manifest, model = _selector_context(context_root)
    changed = json.loads(json.dumps(original))
    expected_source = audit["historical_job_fixture"]["source_feature"]
    for kind, group in (("support", "supports"), ("load", "loads")):
        feature, _identities, historical, effective = _audited_feature(
            audit, manifest, model, kind
        )
        records = changed.get(group)
        if not isinstance(records, list) or not records:
            raise RustH0AuthorizationError(f"frozen mechanical job has no {kind} records")
        for record in records:
            selector = record.get("select", {})
            if selector.get("feature") != expected_source:
                raise RustH0AuthorizationError(f"frozen mechanical job {kind} feature differs from boundary audit")
            if selector.get("plane") != historical.get(f"{kind}_plane"):
                raise RustH0AuthorizationError(f"frozen mechanical job {kind} plane differs from boundary audit")
            if kind == "load" and (
                record.get("vector_mpa") != historical.get("traction_mpa")
                or record.get("vector_mpa") != effective.get("traction_mpa")
            ):
                raise RustH0AuthorizationError("frozen mechanical job traction differs from boundary audit")
            selector["feature"] = feature
    changed["order"] = quadrature_order
    payload = (json.dumps(changed, indent=2, allow_nan=False) + "\n").encode("utf-8")
    if gate._read_json_bytes(payload, "q-specific mechanical job") != changed:
        raise RustH0AuthorizationError("q-specific job preparation changed an unapproved field")
    return payload


def _verify_campaign_process_environment(environment: dict[str, Any]) -> None:
    wrapper = environment.get("process_local_protocol_wrapper", {})
    if wrapper.get("thread_controls") != REQUIRED_THREAD_CONTROLS:
        raise RustH0AuthorizationError("campaign wrapper thread controls differ from the frozen protocol")
    for name, value in REQUIRED_THREAD_CONTROLS.items():
        if os.environ.get(name) != value:
            raise RustH0AuthorizationError(f"process is missing campaign thread control {name}={value}")
    if "RAYON_NUM_THREADS" in os.environ:
        raise RustH0AuthorizationError("RAYON_NUM_THREADS must remain unset for the frozen pilot")

    capacity_cpus = environment.get("cpu", {}).get("highest_capacity_logical_cpu_ids")
    if not isinstance(capacity_cpus, list) or not capacity_cpus:
        raise RustH0AuthorizationError("campaign environment has no frozen highest-capacity CPU list")
    if not hasattr(os, "sched_getaffinity"):
        raise RustH0AuthorizationError("process-local CPU affinity cannot be verified on this platform")
    affinity = os.sched_getaffinity(0)
    if len(affinity) != 1 or next(iter(affinity)) not in capacity_cpus:
        raise RustH0AuthorizationError("process is not pinned to one frozen highest-capacity CPU")


def _expected_cli_argv(
    environment: dict[str, Any],
    model_path: Path,
    job_path: Path,
    output_path: Path,
) -> list[str]:
    record = environment.get("campaign_executables", {}).get("rust_cli", {})
    raw_binary_path = record.get("path")
    if not isinstance(raw_binary_path, str):
        raise RustH0AuthorizationError("campaign environment is missing the frozen Rust CLI path")
    binary_path = Path(raw_binary_path).resolve(strict=True)
    if not os.access(binary_path, os.X_OK):
        raise RustH0AuthorizationError("frozen Rust CLI is not executable")
    return [
        str(binary_path),
        "solve-job",
        str(model_path),
        str(job_path),
        str(output_path),
    ]


def _expected_assembly_argv(
    environment: dict[str, Any],
    manifest_path: Path,
    quadrature_order: int,
    output_path: Path,
    sequence_sha256: str,
) -> list[str]:
    record = environment.get("campaign_executables", {}).get(
        "rust_h0_assembly_driver", {}
    )
    raw_binary_path = record.get("path")
    if not isinstance(raw_binary_path, str):
        raise RustH0AuthorizationError("campaign environment is missing the Rust h0 assembly path")
    binary_path = Path(raw_binary_path).resolve(strict=True)
    if not os.access(binary_path, os.X_OK):
        raise RustH0AuthorizationError("frozen Rust h0 assembly driver is not executable")
    return [
        str(binary_path),
        str(manifest_path.resolve()),
        f"q{quadrature_order}",
        str(output_path),
        sequence_sha256,
    ]


def _invoke_cli(argv: list[str], cwd: Path) -> subprocess.CompletedProcess[bytes]:
    return subprocess.run(argv, cwd=cwd, check=False)


def _new_output_path(output_path: Path) -> Path:
    requested = output_path.expanduser()
    if requested.exists() or requested.is_symlink():
        raise RustH0AuthorizationError("refusing to overwrite an existing Rust pilot result")
    result_path = requested.parent.resolve() / requested.name
    if result_path.exists() or result_path.is_symlink():
        raise RustH0AuthorizationError("refusing to overwrite an existing Rust pilot result")
    return result_path


def _new_output_pair(
    assembly_output_path: Path, solve_output_path: Path, quadrature_order: int
) -> tuple[Path, Path, Path]:
    assembly_path = _new_output_path(assembly_output_path)
    result_path = _new_output_path(solve_output_path)
    if (
        assembly_path == result_path
        or assembly_path in result_path.parents
        or result_path in assembly_path.parents
    ):
        raise RustH0AuthorizationError("Rust assembly and solve output paths overlap")
    job_path = result_path.with_name(f".{result_path.name}.q{quadrature_order}.job.json")
    if (
        job_path in {assembly_path, result_path}
        or job_path in result_path.parents
        or result_path in job_path.parents
        or job_path in assembly_path.parents
        or assembly_path in job_path.parents
        or job_path.exists()
        or job_path.is_symlink()
    ):
        raise RustH0AuthorizationError("temporary Rust job path overlaps an output or already exists")
    return assembly_path, result_path, job_path


def _load_frozen_pilot(
    root: Path,
    quadrature_order: int,
    assembly_output_path: Path,
    solve_output_path: Path,
) -> FrozenRustPilot:
    if quadrature_order not in gate.ALLOWED_QUADRATURE_ORDERS:
        raise RustH0AuthorizationError("only frozen q16 and q32 runs are admitted")
    assembly_path, result_path, job_path = _new_output_pair(
        assembly_output_path, solve_output_path, quadrature_order
    )
    manifest_path = root / gate.MANIFEST_RELATIVE
    sequence_path = root / gate.SEQUENCE_RELATIVE
    index_path = root / gate.INDEX_RELATIVE
    manifest_bytes = manifest_path.read_bytes()
    sequence_bytes = sequence_path.read_bytes()
    manifest, manifest_sha, sequence_sha = gate.validate_frozen_bytes(
        manifest_bytes,
        sequence_bytes,
        quadrature_order,
        frozen_manifest_bytes=manifest_path.read_bytes(),
        frozen_sequence_bytes=sequence_path.read_bytes(),
        expected_manifest_sha256=gate.MANIFEST_SHA256,
        expected_sequence_sha256=gate.PILOT_SEQUENCE_SHA256,
    )
    if gate.sha256(index_path.read_bytes()) != gate.MANIFEST_INDEX_SHA256:
        raise RustH0AuthorizationError("manifest index SHA-256 differs from the frozen index")
    model_path, _recipe_path, frozen_job_bytes = _read_frozen_sources(root, manifest)
    job_bytes = _job_bytes_at_order(frozen_job_bytes, quadrature_order, root=root)
    return FrozenRustPilot(
        root=root,
        quadrature_order=quadrature_order,
        assembly_path=assembly_path,
        result_path=result_path,
        job_path=job_path,
        job_bytes=job_bytes,
        model_path=model_path,
        manifest_sha256=manifest_sha,
        sequence_sha256=sequence_sha,
    )


def _authorize_rust_pilot(
    frozen: FrozenRustPilot,
    authorization_path: Path,
    quadrature_order: int,
) -> AuthorizedRustPilot:
    root = frozen.root
    gate._require_committed_inputs(root, authorization_path)
    gate_path = root / gate.GATE_RELATIVE
    environment_path = root / gate.ENVIRONMENT_RELATIVE
    oracle_environment_path = root / gate.ORACLE_ENVIRONMENT_RELATIVE
    gate_data = gate._read_json_bytes(gate_path.read_bytes(), "tracked pre-run gate")
    authorization_bytes = authorization_path.read_bytes()
    authorization = gate._read_json_bytes(authorization_bytes, "explicit pre-run authorization")
    current_hashes = gate._current_input_hashes(root)
    expected_environment_hash = gate_data.get("passed", {}).get(
        "campaign_environment_snapshot", {}
    ).get("file_sha256")
    if expected_environment_hash != current_hashes["campaign_environment"]:
        raise RustH0AuthorizationError("campaign environment file does not match the tracked gate")
    if gate.sha256(oracle_environment_path.read_bytes()) != current_hashes["oracle_environment"]:
        raise RustH0AuthorizationError("oracle environment hash changed during validation")
    gate.validate_authorization_record(
        authorization,
        gate_data,
        manifest_sha256=frozen.manifest_sha256,
        sequence_sha256=frozen.sequence_sha256,
        quadrature_order=quadrature_order,
        current_input_sha256=current_hashes,
    )
    current_binaries, environment = gate._read_pinned_campaign_binaries(root)
    gate.validate_authorization_record(
        authorization,
        gate_data,
        manifest_sha256=frozen.manifest_sha256,
        sequence_sha256=frozen.sequence_sha256,
        quadrature_order=quadrature_order,
        current_input_sha256=current_hashes,
        current_binary_sha256=current_binaries,
    )
    gate._verify_authorized_bundle_directories(root, authorization)
    assembly_command = _expected_assembly_argv(
        environment,
        root / gate.MANIFEST_RELATIVE,
        quadrature_order,
        frozen.assembly_path,
        frozen.sequence_sha256,
    )
    assembly_command_key = f"rust_assembly_q{quadrature_order}"
    if authorization["commands"][assembly_command_key] != assembly_command:
        raise RustH0AuthorizationError(
            f"Rust assembly argv does not match authorized {assembly_command_key} command"
        )
    command = _expected_cli_argv(
        environment,
        frozen.model_path,
        frozen.job_path,
        frozen.result_path,
    )
    command_key = f"rust_q{quadrature_order}"
    if authorization["commands"][command_key] != command:
        raise RustH0AuthorizationError(
            f"Rust solve-job argv does not match authorized {command_key} command"
        )
    _verify_campaign_process_environment(environment)
    return AuthorizedRustPilot(
        frozen=frozen,
        authorization=authorization,
        authorization_bytes=authorization_bytes,
        current_hashes=current_hashes,
        current_binaries=current_binaries,
        assembly_command=assembly_command,
        command=command,
    )


def _revalidate_before_invoke(
    authorized: AuthorizedRustPilot, *, assembly_sha256: str | None = None
) -> None:
    frozen = authorized.frozen
    gate._require_committed_inputs(
        frozen.root, frozen.root / gate.AUTHORIZATION_RELATIVE
    )
    latest_hashes = gate._current_input_hashes(frozen.root)
    auth_path = frozen.root / gate.AUTHORIZATION_RELATIVE
    if (
        latest_hashes != authorized.current_hashes
        or auth_path.read_bytes() != authorized.authorization_bytes
    ):
        raise RustH0AuthorizationError("pilot inputs changed during Rust pre-run validation")
    latest_binaries, latest_environment = gate._read_pinned_campaign_binaries(frozen.root)
    if latest_binaries != authorized.current_binaries:
        raise RustH0AuthorizationError("campaign executable changed during Rust pre-run validation")
    gate._verify_authorized_bundle_directories(frozen.root, authorized.authorization)
    _verify_campaign_process_environment(latest_environment)
    if assembly_sha256 is None:
        if frozen.assembly_path.exists() or frozen.assembly_path.is_symlink():
            raise RustH0AuthorizationError("Rust assembly output appeared before invocation")
    elif (
        frozen.assembly_path.is_symlink()
        or not frozen.assembly_path.is_file()
        or gate.sha256(frozen.assembly_path.read_bytes()) != assembly_sha256
    ):
        raise RustH0AuthorizationError("Rust K/F output changed during pre-solve validation")
    for path in (frozen.result_path, frozen.job_path):
        if path.exists() or path.is_symlink():
            raise RustH0AuthorizationError("Rust pilot output or temporary job path is no longer new")


def _read_assembly_output(authorized: AuthorizedRustPilot) -> tuple[bytes, dict[str, Any]]:
    frozen = authorized.frozen
    if frozen.assembly_path.is_symlink() or not frozen.assembly_path.is_file():
        raise RustH0AuthorizationError("Rust h0 assembly driver did not publish its K/F JSON")
    assembly_bytes = frozen.assembly_path.read_bytes()
    assembly = gate._read_json_bytes(assembly_bytes, "Rust h0 assembly output")
    if (
        not assembly_bytes
        or assembly.get("schema") != "rust_gismo_fieldcraft_h0_assembly_v1"
        or assembly.get("case") != "x64_y64"
        or assembly.get("level") != 0
        or assembly.get("quadrature_order") != frozen.quadrature_order
        or assembly.get("mechanics_solved") is not False
        or assembly.get("source_manifest_sha256") != frozen.manifest_sha256
        or assembly.get("authorization_record_sha256")
        != gate.sha256(authorized.authorization_bytes)
        or not isinstance(assembly.get("matrix_offsets"), list)
        or not isinstance(assembly.get("matrix_columns"), list)
        or not isinstance(assembly.get("matrix_block_values_row_major"), list)
        or not isinstance(assembly.get("rhs_interleaved_xyz"), list)
    ):
        raise RustH0AuthorizationError("Rust K/F output does not match the authorized unsolved h0 assembly")
    return assembly_bytes, assembly


def _discard_generated_path(path: Path) -> None:
    if path.is_symlink() or path.is_file():
        path.unlink(missing_ok=True)
    elif path.is_dir():
        path.rmdir()


def _run_solve_job(authorized: AuthorizedRustPilot) -> tuple[bytes, dict[str, Any]]:
    frozen = authorized.frozen
    if frozen.job_path.exists() or frozen.job_path.is_symlink():
        raise RustH0AuthorizationError("refusing to overwrite an existing temporary Rust job")
    with frozen.job_path.open("xb") as stream:
        stream.write(frozen.job_bytes)
        stream.flush()
        os.fsync(stream.fileno())
    try:
        completed = _invoke_cli(authorized.command, frozen.root)
    finally:
        _discard_generated_path(frozen.job_path)
    if completed.returncode != 0:
        raise RustH0AuthorizationError(
            f"pinned Rust solve-job exited with status {completed.returncode}"
        )
    if frozen.result_path.is_symlink() or not frozen.result_path.is_file():
        raise RustH0AuthorizationError("pinned Rust solve-job did not publish a result")
    result_bytes = frozen.result_path.read_bytes()
    if not result_bytes:
        raise RustH0AuthorizationError("pinned Rust solve-job result is empty")
    return result_bytes, gate._read_json_bytes(result_bytes, "Rust solve-job result")


def _invoke_authorized_cli(authorized: AuthorizedRustPilot) -> dict[str, Any]:
    frozen = authorized.frozen
    frozen.assembly_path.parent.mkdir(parents=True, exist_ok=True)
    frozen.result_path.parent.mkdir(parents=True, exist_ok=True)
    succeeded = False
    try:
        assembly_completed = _invoke_cli(authorized.assembly_command, frozen.root)
        if assembly_completed.returncode != 0:
            raise RustH0AuthorizationError(
                f"pinned Rust h0 assembly exited with status {assembly_completed.returncode}"
            )
        assembly_bytes, assembly = _read_assembly_output(authorized)
        assembly_digest = gate.sha256(assembly_bytes)
        _revalidate_before_invoke(authorized, assembly_sha256=assembly_digest)
        result_bytes, result = _run_solve_job(authorized)
        if gate.sha256(frozen.assembly_path.read_bytes()) != assembly_digest:
            raise RustH0AuthorizationError("Rust K/F output changed during solve-job execution")
        succeeded = True
        return {
            "status": "solved",
            "quadrature_order": frozen.quadrature_order,
            "authorization_record_sha256": gate.sha256(authorized.authorization_bytes),
            "result_path": frozen.result_path.as_posix(),
            "result_sha256": gate.sha256(result_bytes),
            "job_sha256": gate.sha256(frozen.job_bytes),
            "model_sha256": gate.sha256(frozen.model_path.read_bytes()),
            "command_argv": authorized.command,
            "result_schema": result.get("schema"),
            "assembly_result_path": frozen.assembly_path.as_posix(),
            "assembly_result_sha256": assembly_digest,
            "assembly_command_argv": authorized.assembly_command,
            "assembly_result_schema": assembly.get("schema"),
            "assembly_mechanics_solved": assembly.get("mechanics_solved"),
        }
    finally:
        _discard_generated_path(frozen.job_path)
        if not succeeded:
            _discard_generated_path(frozen.assembly_path)
            _discard_generated_path(frozen.result_path)


def run_authorized_reference(
    *,
    quadrature_order: int,
    authorization_path: Path,
    assembly_output_path: Path,
    output_path: Path,
) -> dict[str, Any]:
    root = ROOT.resolve()
    try:
        gate._require_committed_inputs(root, authorization_path)
        frozen = _load_frozen_pilot(
            root, quadrature_order, assembly_output_path, output_path
        )
        authorized = _authorize_rust_pilot(frozen, authorization_path, quadrature_order)
        _revalidate_before_invoke(authorized)
        return _invoke_authorized_cli(authorized)
    except gate.PreRunAuthorizationError as error:
        raise RustH0AuthorizationError(str(error)) from error


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--authorization-record", type=Path, default=ROOT / gate.AUTHORIZATION_RELATIVE
    )
    parser.add_argument(
        "--quadrature-order", type=int, choices=gate.ALLOWED_QUADRATURE_ORDERS, required=True
    )
    parser.add_argument("--assembly-output", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    receipt = run_authorized_reference(
        quadrature_order=args.quadrature_order,
        authorization_path=args.authorization_record,
        assembly_output_path=args.assembly_output,
        output_path=args.output,
    )
    print(json.dumps(receipt, sort_keys=True))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except RustH0AuthorizationError as error:
        print(f"refused before Rust FieldCraft assembly/solve-job: {error}", file=sys.stderr)
        raise SystemExit(2) from error
