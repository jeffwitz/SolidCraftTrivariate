#!/usr/bin/env python3
"""Run only the explicitly authorized frozen Rust FieldCraft h0 solve-job.

The general ``solidcraft-trivariate solve-job`` CLI remains ungated. This
wrapper admits only the frozen x64_y64 h0 model/job, q16 or q32, and the exact
``commands.rust_q16`` or ``commands.rust_q32`` argv pinned in the committed
authorization record. Those argv arrays describe the child Rust CLI process
after the environment wrapper: executable, ``solve-job``, model, temporary job
copy, and new result path. The Python wrapper never constructs or solves the
mechanical system itself.
"""

from __future__ import annotations

import argparse
import json
import os
import re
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
JOB_ORDER_LINE = re.compile(rb'(?m)^([ \t]*"order"[ \t]*:[ \t]*)8([ \t]*,?[ \t]*)$')


class RustH0AuthorizationError(RuntimeError):
    """The frozen pilot prerequisites do not authorize a Rust solve-job."""


@dataclass(frozen=True)
class FrozenRustPilot:
    root: Path
    quadrature_order: int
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


def _job_bytes_at_order(job_bytes: bytes, quadrature_order: int) -> bytes:
    matches = list(JOB_ORDER_LINE.finditer(job_bytes))
    if len(matches) != 1:
        raise RustH0AuthorizationError("frozen job must have exactly one top-level order field")
    original = gate._read_json_bytes(job_bytes, "frozen mechanical job")
    if original.get("order") != FROZEN_JOB_ORDER:
        raise RustH0AuthorizationError("frozen mechanical job order changed")
    changed_bytes = JOB_ORDER_LINE.sub(
        lambda match: match.group(1) + str(quadrature_order).encode("ascii") + match.group(2),
        job_bytes,
        count=1,
    )
    changed = gate._read_json_bytes(changed_bytes, "q-specific mechanical job")
    expected = dict(original)
    expected["order"] = quadrature_order
    if changed != expected:
        raise RustH0AuthorizationError("quadrature preparation changed more than the job order")
    return changed_bytes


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


def _load_frozen_pilot(root: Path, quadrature_order: int, output_path: Path) -> FrozenRustPilot:
    if quadrature_order not in gate.ALLOWED_QUADRATURE_ORDERS:
        raise RustH0AuthorizationError("only frozen q16 and q32 runs are admitted")
    result_path = _new_output_path(output_path)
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
    job_bytes = _job_bytes_at_order(frozen_job_bytes, quadrature_order)
    job_path = result_path.with_name(f".{result_path.name}.q{quadrature_order}.job.json")
    if job_path.exists() or job_path.is_symlink():
        raise RustH0AuthorizationError("refusing to overwrite an existing temporary job input")
    return FrozenRustPilot(
        root=root,
        quadrature_order=quadrature_order,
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
        command=command,
    )


def _revalidate_before_invoke(authorized: AuthorizedRustPilot) -> None:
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
    for path in (frozen.result_path, frozen.job_path):
        if path.exists() or path.is_symlink():
            raise RustH0AuthorizationError("Rust pilot output or temporary job path is no longer new")


def _invoke_authorized_cli(authorized: AuthorizedRustPilot) -> dict[str, Any]:
    frozen = authorized.frozen
    frozen.result_path.parent.mkdir(parents=True, exist_ok=True)
    with frozen.job_path.open("xb") as stream:
        stream.write(frozen.job_bytes)
        stream.flush()
        os.fsync(stream.fileno())
    try:
        completed = _invoke_cli(authorized.command, frozen.root)
    finally:
        frozen.job_path.unlink(missing_ok=True)
    if completed.returncode != 0:
        raise RustH0AuthorizationError(
            f"pinned Rust solve-job exited with status {completed.returncode}"
        )
    if not frozen.result_path.is_file() or not frozen.result_path.read_bytes():
        raise RustH0AuthorizationError("pinned Rust solve-job did not publish a result")
    result_bytes = frozen.result_path.read_bytes()
    result = gate._read_json_bytes(result_bytes, "Rust solve-job result")
    return {
        "status": "solved",
        "quadrature_order": frozen.quadrature_order,
        "result_path": frozen.result_path.as_posix(),
        "result_sha256": gate.sha256(result_bytes),
        "job_sha256": gate.sha256(frozen.job_bytes),
        "model_sha256": gate.sha256(frozen.model_path.read_bytes()),
        "command_argv": authorized.command,
        "result_schema": result.get("schema"),
    }


def run_authorized_reference(
    *,
    quadrature_order: int,
    authorization_path: Path,
    output_path: Path,
) -> dict[str, Any]:
    root = ROOT.resolve()
    try:
        gate._require_committed_inputs(root, authorization_path)
        frozen = _load_frozen_pilot(root, quadrature_order, output_path)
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
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    receipt = run_authorized_reference(
        quadrature_order=args.quadrature_order,
        authorization_path=args.authorization_record,
        output_path=args.output,
    )
    print(json.dumps(receipt, sort_keys=True))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except RustH0AuthorizationError as error:
        print(f"refused before Rust FieldCraft solve-job: {error}", file=sys.stderr)
        raise SystemExit(2) from error
