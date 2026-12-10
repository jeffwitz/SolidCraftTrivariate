#!/usr/bin/env python3
"""Run the frozen SciPy FieldCraft h0 oracle after explicit pre-run approval.

This command intentionally refuses to assemble unless the exact frozen
x64_y64 h0 manifest and pilot sequence are supplied, the tracked pre-run gate
is enabled, and a separate authorization record pins both q16/q32 bundles,
solver binaries, and the refreshed run environment. Synthetic tests exercise
the authorization contract without assembling a FieldCraft model.

The shared authorization schema uses eight named command entries (the names in
``REQUIRED_COMMANDS``); each value is the exact argv vector as a JSON string
array, with no shell-string parsing. The two SciPy entries must equal the
current Python process's ``sys.argv`` exactly as seen after the campaign
environment wrapper: script path followed by option/value tokens, excluding
the Python executable itself.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[3]
REFERENCE_DIR = ROOT / "tests/references/gismo_elasticity"
if str(REFERENCE_DIR) not in sys.path:
    sys.path.insert(0, str(REFERENCE_DIR))

import oracle as structural_oracle  # noqa: E402
import scipy_oracle as reference  # noqa: E402


MANIFEST_RELATIVE = Path(
    "tests/references/gismo_elasticity/manifests/fieldcraft_x64_y64_h0.json"
)
INDEX_RELATIVE = Path("tests/references/gismo_elasticity/manifests/index.json")
SEQUENCE_RELATIVE = Path("docs/results/rust-gismo-fieldcraft-h0-pilot-sequence.md")
GATE_RELATIVE = Path(
    "tests/references/gismo_elasticity/fieldcraft_pre_run_gate_status.json"
)
AUTHORIZATION_RELATIVE = Path(
    "tests/references/gismo_elasticity/fieldcraft_h0_pilot_authorization.json"
)
ENVIRONMENT_RELATIVE = Path("tests/references/gismo_elasticity/campaign_environment.json")
ORACLE_ENVIRONMENT_RELATIVE = Path(
    "tests/references/gismo_elasticity/oracle_environment.json"
)
MAPPER_AUDIT_RELATIVE = Path("tests/references/gismo_elasticity/gismo_mapper_audit.json")
BOUNDARY_AUDIT_RELATIVE = Path(
    "tests/references/gismo_elasticity/boundary_load_audit.json"
)
SCIPY_ORACLE_RELATIVE = Path("tests/references/gismo_elasticity/scipy_oracle.py")
STRUCTURAL_ORACLE_RELATIVE = Path("tests/references/gismo_elasticity/oracle.py")
ORACLE_LOCK_RELATIVE = Path("tests/references/gismo_elasticity/requirements-oracle.lock")
PYTHON_VERSION_RELATIVE = Path("tests/references/gismo_elasticity/python-version.txt")
CAMPAIGN_CAPTURE_SCRIPT_RELATIVE = Path(
    "scripts/benchmarking/gismo_fieldcraft/campaign_environment.py"
)
CAMPAIGN_WRAPPER_RELATIVE = Path(
    "scripts/benchmarking/gismo_fieldcraft/with_campaign_environment.py"
)
RUNNER_RELATIVE = Path("scripts/benchmarking/gismo_fieldcraft/run_scipy_h0_reference.py")
RUST_RUNNER_RELATIVE = Path("scripts/benchmarking/gismo_fieldcraft/run_rust_h0_reference.py")
MECHANICAL_JOB_RELATIVE = Path(
    "tests/references/mechanical_jobs/fieldcraft_bracket_hex_pa5.json"
)
SOURCE_MODEL_RELATIVE = Path("docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json")
SOURCE_RECIPE_RELATIVE = Path("docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.recipe.json")
RUST_ASSEMBLY_SOURCE_RELATIVE = Path("examples/gismo_fieldcraft_h0_assembly.rs")
GISMO_VALIDATOR_SOURCE_RELATIVE = Path("tools/gismo/fieldcraft_elasticity.cpp")
GISMO_SOLVER_SOURCE_RELATIVE = Path("tools/gismo/fieldcraft_elasticity_solver.cpp")
GISMO_INTERNAL_HEADER_RELATIVE = Path("tools/gismo/fieldcraft_elasticity_internal.hpp")
GISMO_CMAKE_RELATIVE = Path("tools/gismo/CMakeLists.txt")
GISMO_PILOT_AUTHORIZATION_SOURCE_RELATIVE = Path(
    "tools/gismo/fieldcraft_pilot_authorization.cpp"
)
BUNDLE_CONVERTER_RELATIVE = Path("scripts/benchmarking/gismo_fieldcraft/export_h0_bundle.py")
CAMPAIGN_ENVIRONMENT_SUPPORT_RELATIVE = Path(
    "scripts/benchmarking/gismo_fieldcraft/campaign_environment_support.py"
)
PILOT_COMPARATOR_RELATIVE = Path("scripts/benchmarking/gismo_fieldcraft/compare_h0_pilot.py")
PILOT_COMPARATOR_CLI_RELATIVE = Path("scripts/benchmarking/gismo_fieldcraft/h0_pilot_cli.py")
PILOT_COMPARATOR_MATRICES_RELATIVE = Path("scripts/benchmarking/gismo_fieldcraft/h0_pilot_matrices.py")
PILOT_COMPARATOR_PROVENANCE_RELATIVE = Path(
    "scripts/benchmarking/gismo_fieldcraft/h0_pilot_provenance.py"
)

MANIFEST_SHA256 = "44bfb65d8ad672c1184cfa76a89df75db3b1d2d3a990f402aef477664d68be36"
MANIFEST_INDEX_SHA256 = "79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7"
PILOT_SEQUENCE_SHA256 = "f9d89b14589b066e0f74d2142a870811ad8c8e068922859641d5078091023d3b"
PROTOCOL_COMMIT = "17cb84e39a15d44f8fa58e248790ad2de18fdeba"
INPUT_REVISION = "8f9639ebc8ab888918dc3722b052476c25911287"
MAPPER_AUDIT_SHA256 = "df3476d40cd831c0c5cce032db14d4cfeb20eeb966900e5f3e9b3118d890e59a"
BOUNDARY_AUDIT_SHA256 = "de2d4f5c66bf734b061230188da6c065c852f7d96de790c6cfb0cecd9a0ff524"
AUTHORIZATION_SCHEMA = "fieldcraft_h0_pilot_authorization_v1"
ALLOWED_QUADRATURE_ORDERS = (16, 32)

REQUIRED_EVIDENCE = (
    "all_pre_run_gates_passed",
    "q16_bundle_read_by_pinned_gismo",
    "q32_bundle_read_by_pinned_gismo",
    "gismo_mechanics_binary_pinned",
    "rust_h0_assembly_binary_pinned",
    "frozen_rust_cli_binary_pinned",
    "campaign_environment_refreshed_after_builds",
    "locked_scipy_environment_verified",
)
REQUIRED_COMMANDS = (
    "scipy_q16",
    "scipy_q32",
    "rust_assembly_q16",
    "rust_assembly_q32",
    "rust_q16",
    "rust_q32",
    "gismo_q16",
    "gismo_q32",
)
REQUIRED_BUNDLE_FILES = (
    "geometry.xml",
    "geometry-map.json",
    "analysis-map.json",
    "boundary-map.json",
    "source-manifest.json",
    "export-audit.json",
)

TRACKED_INPUTS = {
    "manifest": MANIFEST_RELATIVE,
    "manifest_index": INDEX_RELATIVE,
    "pilot_sequence": SEQUENCE_RELATIVE,
    "pre_run_gate": GATE_RELATIVE,
    "campaign_environment": ENVIRONMENT_RELATIVE,
    "oracle_environment": ORACLE_ENVIRONMENT_RELATIVE,
    "gismo_mapper_audit": MAPPER_AUDIT_RELATIVE,
    "boundary_load_audit": BOUNDARY_AUDIT_RELATIVE,
    "scipy_oracle": SCIPY_ORACLE_RELATIVE,
    "structural_oracle": STRUCTURAL_ORACLE_RELATIVE,
    "oracle_lock": ORACLE_LOCK_RELATIVE,
    "python_version": PYTHON_VERSION_RELATIVE,
    "pilot_protocol": Path("docs/results/rust-gismo-fieldcraft-elasticity-protocol.md"),
    "campaign_capture_script": CAMPAIGN_CAPTURE_SCRIPT_RELATIVE,
    "runner": RUNNER_RELATIVE,
    "rust_runner": RUST_RUNNER_RELATIVE,
    "mechanical_job": MECHANICAL_JOB_RELATIVE,
    "source_model": SOURCE_MODEL_RELATIVE,
    "source_recipe": SOURCE_RECIPE_RELATIVE,
    "campaign_wrapper": CAMPAIGN_WRAPPER_RELATIVE,
    "rust_h0_assembly_source": RUST_ASSEMBLY_SOURCE_RELATIVE,
    "gismo_validator_source": GISMO_VALIDATOR_SOURCE_RELATIVE,
    "gismo_solver_source": GISMO_SOLVER_SOURCE_RELATIVE,
    "gismo_internal_header": GISMO_INTERNAL_HEADER_RELATIVE,
    "gismo_cmake": GISMO_CMAKE_RELATIVE,
    "gismo_pilot_authorization_source": GISMO_PILOT_AUTHORIZATION_SOURCE_RELATIVE,
    "bundle_converter": BUNDLE_CONVERTER_RELATIVE,
    "campaign_environment_support": CAMPAIGN_ENVIRONMENT_SUPPORT_RELATIVE,
    "pilot_comparator": PILOT_COMPARATOR_RELATIVE,
    "pilot_comparator_cli": PILOT_COMPARATOR_CLI_RELATIVE,
    "pilot_comparator_matrices": PILOT_COMPARATOR_MATRICES_RELATIVE,
    "pilot_comparator_provenance": PILOT_COMPARATOR_PROVENANCE_RELATIVE,
}


class PreRunAuthorizationError(RuntimeError):
    """The frozen pilot prerequisites do not authorize a FieldCraft solve."""


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _read_json_bytes(data: bytes, label: str) -> dict[str, Any]:
    try:
        value = json.loads(data)
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise PreRunAuthorizationError(f"{label} is not valid JSON") from error
    if not isinstance(value, dict):
        raise PreRunAuthorizationError(f"{label} must be a JSON object")
    return value


def validate_frozen_bytes(
    manifest_bytes: bytes,
    sequence_bytes: bytes,
    quadrature_order: int,
    *,
    frozen_manifest_bytes: bytes,
    frozen_sequence_bytes: bytes,
    expected_manifest_sha256: str = MANIFEST_SHA256,
    expected_sequence_sha256: str = PILOT_SEQUENCE_SHA256,
) -> tuple[dict[str, Any], str, str]:
    """Check exact frozen inputs before any field assembly is reachable.

    The byte fixtures and expected hashes are explicit parameters only so the
    pure guard can be unit-tested with synthetic data. The CLI always supplies
    the tracked frozen files and module constants.
    """
    if quadrature_order not in ALLOWED_QUADRATURE_ORDERS:
        raise PreRunAuthorizationError("only frozen q16 and q32 runs are admitted")
    manifest_digest = sha256(manifest_bytes)
    sequence_digest = sha256(sequence_bytes)
    if manifest_bytes != frozen_manifest_bytes or manifest_digest != expected_manifest_sha256:
        raise PreRunAuthorizationError("manifest is not the byte-identical frozen x64_y64 h0 input")
    if sequence_bytes != frozen_sequence_bytes or sequence_digest != expected_sequence_sha256:
        raise PreRunAuthorizationError("pilot sequence is not the byte-identical frozen procedure")
    manifest = _read_json_bytes(manifest_bytes, "h0 manifest")
    if (
        manifest.get("schema") != structural_oracle.SCHEMA
        or manifest.get("case") != "x64_y64"
        or manifest.get("frozen_protocol_commit") != PROTOCOL_COMMIT
        or manifest.get("frozen_input_revision") != INPUT_REVISION
        or manifest.get("space", {}).get("level") != 0
    ):
        raise PreRunAuthorizationError("manifest provenance is outside the frozen h0 pilot")
    return manifest, manifest_digest, sequence_digest


def _require_digest(value: Any, label: str) -> str:
    if not isinstance(value, str) or len(value) != 64:
        raise PreRunAuthorizationError(f"{label} must be a SHA-256 digest")
    if any(character not in "0123456789abcdef" for character in value):
        raise PreRunAuthorizationError(f"{label} must be a lowercase SHA-256 digest")
    return value


def validate_authorization_record(
    authorization: dict[str, Any],
    gate: dict[str, Any],
    *,
    manifest_sha256: str,
    sequence_sha256: str,
    quadrature_order: int,
    current_input_sha256: dict[str, str],
    current_binary_sha256: dict[str, str] | None = None,
) -> None:
    """Require the committed pre-run evidence contract for this exact pilot."""
    if quadrature_order not in ALLOWED_QUADRATURE_ORDERS:
        raise PreRunAuthorizationError("only frozen q16 and q32 runs are admitted")
    if (
        gate.get("schema") != "fieldcraft_elasticity_pre_run_gate_status_v1"
        or gate.get("frozen_protocol_commit") != PROTOCOL_COMMIT
        or gate.get("frozen_input_revision") != INPUT_REVISION
        or gate.get("pilot_sequence_sha256") != sequence_sha256
        or gate.get("fieldcraft_solve_enabled") is not True
    ):
        raise PreRunAuthorizationError("tracked FieldCraft pre-run gate is disabled or mismatched")
    campaign_gate = gate.get("passed", {}).get("campaign_environment_snapshot", {})
    if (
        campaign_gate.get("campaign_launch_allowed") is not True
        or campaign_gate.get("gismo_campaign_mechanics_binary_pinned") is not True
        or campaign_gate.get("file_sha256") != current_input_sha256.get("campaign_environment")
    ):
        raise PreRunAuthorizationError("campaign environment is not refreshed and pinned")

    if (
        authorization.get("schema") != AUTHORIZATION_SCHEMA
        or authorization.get("status") != "authorized"
        or authorization.get("fieldcraft_h0_pilot_authorized") is not True
        or authorization.get("case") != "x64_y64"
        or authorization.get("level") != 0
        or authorization.get("quadrature_orders") != [16, 32]
        or authorization.get("pilot_sequence_sha256") != sequence_sha256
        or authorization.get("manifest_sha256") != manifest_sha256
    ):
        raise PreRunAuthorizationError("explicit pre-run record does not authorize this frozen pilot")

    evidence = authorization.get("evidence", {})
    if not isinstance(evidence, dict) or set(evidence) != set(REQUIRED_EVIDENCE):
        raise PreRunAuthorizationError(
            "pre-run record evidence must contain exactly the eight required keys"
        )
    missing = [name for name in REQUIRED_EVIDENCE if evidence.get(name) is not True]
    if missing:
        raise PreRunAuthorizationError(
            "pre-run record is missing passed evidence: " + ", ".join(missing)
        )

    expected_inputs = {
        "manifest": manifest_sha256,
        "pilot_sequence": sequence_sha256,
        "manifest_index": MANIFEST_INDEX_SHA256,
        "gismo_mapper_audit": MAPPER_AUDIT_SHA256,
        "boundary_load_audit": BOUNDARY_AUDIT_SHA256,
    }
    input_digests = authorization.get("input_sha256", {})
    if not isinstance(input_digests, dict) or set(input_digests) != set(current_input_sha256):
        raise PreRunAuthorizationError("pre-run record must pin exactly the tracked frozen inputs")
    for name, expected in expected_inputs.items():
        if input_digests.get(name) != expected:
            raise PreRunAuthorizationError(f"pre-run record has a mismatched {name} hash")
    for name, current in current_input_sha256.items():
        if input_digests.get(name) != current:
            raise PreRunAuthorizationError(f"pre-run record does not pin the current {name} file")

    binaries = authorization.get("binary_sha256", {})
    for name in ("gismo_mechanics", "rust_h0_assembly", "frozen_rust_cli"):
        value = _require_digest(binaries.get(name), f"{name} binary hash")
        if current_binary_sha256 is not None and value != current_binary_sha256.get(name):
            raise PreRunAuthorizationError(f"pre-run record does not pin the current {name} binary")

    bundles = authorization.get("bundle_file_sha256", {})
    if not isinstance(bundles, dict) or set(bundles) != {
        f"q{order}" for order in ALLOWED_QUADRATURE_ORDERS
    }:
        raise PreRunAuthorizationError("pre-run record must pin exactly the q16 and q32 bundles")
    for order in ALLOWED_QUADRATURE_ORDERS:
        bundle = bundles.get(f"q{order}")
        if not isinstance(bundle, dict) or set(bundle) != set(REQUIRED_BUNDLE_FILES):
            raise PreRunAuthorizationError(
                f"q{order} bundle must pin all six required files"
            )
        for filename in REQUIRED_BUNDLE_FILES:
            _require_digest(bundle.get(filename), f"q{order} {filename} hash")

    commands = authorization.get("commands", {})
    if not isinstance(commands, dict) or set(commands) != set(REQUIRED_COMMANDS):
        raise PreRunAuthorizationError("pre-run record must pin all eight named command argv vectors")
    for name in REQUIRED_COMMANDS:
        argv = commands.get(name)
        if (
            not isinstance(argv, list)
            or not argv
            or any(not isinstance(argument, str) or not argument for argument in argv)
        ):
            raise PreRunAuthorizationError(f"pre-run record is missing argv for {name}")


def validate_authorized_scipy_argv(
    commands: dict[str, Any], quadrature_order: int, invocation_argv: list[str]
) -> None:
    """Require this process's exact argv to match its q16/q32 authorization."""
    if quadrature_order not in ALLOWED_QUADRATURE_ORDERS:
        raise PreRunAuthorizationError("only frozen q16 and q32 runs are admitted")
    command_name = f"scipy_q{quadrature_order}"
    if commands.get(command_name) != invocation_argv:
        raise PreRunAuthorizationError(
            f"current process argv does not match the authorized {command_name} command"
        )


def _bundle_directory_from_gismo_argv(root: Path, argv: list[str], order: int) -> Path:
    positions = [index for index, argument in enumerate(argv) if argument == "--bundle"]
    if len(positions) != 1 or positions[0] + 1 >= len(argv):
        raise PreRunAuthorizationError(
            f"authorized gismo_q{order} argv must contain exactly one --bundle DIR"
        )
    bundle_argument = Path(argv[positions[0] + 1])
    bundle_directory = bundle_argument if bundle_argument.is_absolute() else root / bundle_argument
    bundle_directory = bundle_directory.resolve()
    if not bundle_directory.is_dir():
        raise PreRunAuthorizationError(f"authorized gismo_q{order} bundle directory is missing")
    return bundle_directory


def _verify_authorized_bundle_directories(
    root: Path, authorization: dict[str, Any]
) -> dict[str, str]:
    """Verify actual q16/q32 bundle contents against authorization pins."""
    commands = authorization["commands"]
    bundle_hashes = authorization["bundle_file_sha256"]
    resolved: dict[str, str] = {}
    actual_hashes: dict[str, dict[str, str]] = {}
    actual_bytes: dict[str, dict[str, bytes]] = {}
    for order in ALLOWED_QUADRATURE_ORDERS:
        name = f"q{order}"
        directory = _bundle_directory_from_gismo_argv(
            root, commands[f"gismo_{name}"], order
        )
        if directory.as_posix() in resolved.values():
            raise PreRunAuthorizationError("q16 and q32 commands must name distinct bundle directories")
        actual_hashes[name] = {}
        actual_bytes[name] = {}
        for filename in REQUIRED_BUNDLE_FILES:
            path = directory / filename
            if not path.is_file():
                raise PreRunAuthorizationError(f"{name} bundle file is missing: {filename}")
            contents = path.read_bytes()
            actual = sha256(contents)
            expected = bundle_hashes[name][filename]
            if actual != expected:
                raise PreRunAuthorizationError(f"{name} bundle file hash mismatch: {filename}")
            actual_hashes[name][filename] = actual
            actual_bytes[name][filename] = contents
        resolved[name] = directory.as_posix()
    invariant_files = (
        "geometry.xml",
        "geometry-map.json",
        "boundary-map.json",
        "source-manifest.json",
    )
    for filename in invariant_files:
        if actual_hashes["q16"][filename] != actual_hashes["q32"][filename]:
            raise PreRunAuthorizationError(
                f"q16 and q32 bundles differ in invariant geometry/source file: {filename}"
            )
    _validate_bundle_quadrature_records(authorization, actual_bytes)
    return resolved


def _validate_bundle_quadrature_records(
    authorization: dict[str, Any], bundle_bytes: dict[str, dict[str, bytes]]
) -> None:
    """Tie each analysis map and export audit to its named q-specific bundle."""
    index_digest = authorization["input_sha256"]["manifest_index"]
    for order in ALLOWED_QUADRATURE_ORDERS:
        name = f"q{order}"
        source_digest = sha256(bundle_bytes[name]["source-manifest.json"])
        analysis = _read_json_bytes(
            bundle_bytes[name]["analysis-map.json"], f"{name} analysis map"
        )
        audit = _read_json_bytes(bundle_bytes[name]["export-audit.json"], f"{name} export audit")
        request = analysis.get("quadrature_request", {})
        if (
            request.get("requested_order") != order
            or request.get("qA") != 0
            or request.get("qB") != order
            or analysis.get("source_manifest_sha256") != source_digest
            or analysis.get("manifest_index_sha256") != index_digest
        ):
            raise PreRunAuthorizationError(f"{name} analysis map does not match the frozen bundle inputs")
        if (
            audit.get("quadrature_request") != request
            or audit.get("source_manifest_sha256") != source_digest
            or audit.get("manifest_index_sha256") != index_digest
            or audit.get("mechanics_assembled_or_solved") is not False
        ):
            raise PreRunAuthorizationError(f"{name} export audit does not match its analysis map")


def _current_input_hashes(root: Path) -> dict[str, str]:
    return {name: sha256((root / relative).read_bytes()) for name, relative in TRACKED_INPUTS.items()}


def _require_committed_inputs(root: Path, authorization_path: Path) -> None:
    """Require all run inputs and the authorization record to match clean HEAD."""
    tracked = dict(TRACKED_INPUTS)
    expected_authorization_path = (root / AUTHORIZATION_RELATIVE).resolve()
    if authorization_path.resolve() != expected_authorization_path:
        raise PreRunAuthorizationError("authorization record must use the shared tracked path")
    tracked["authorization_record"] = AUTHORIZATION_RELATIVE

    for label, relative in tracked.items():
        path_text = relative.as_posix()
        target = root / relative
        if not target.is_file():
            raise PreRunAuthorizationError(f"tracked pilot input is missing: {label}")
        listed = subprocess.run(
            ["git", "ls-files", "--error-unmatch", "--", path_text],
            cwd=root,
            check=False,
            capture_output=True,
        )
        if listed.returncode != 0:
            raise PreRunAuthorizationError(f"pilot input is not tracked: {label}")
        status = subprocess.run(
            ["git", "status", "--porcelain", "--", path_text],
            cwd=root,
            check=False,
            capture_output=True,
        )
        if status.returncode != 0 or status.stdout.strip():
            raise PreRunAuthorizationError(f"pilot input is dirty relative to HEAD: {label}")
        committed = subprocess.run(
            ["git", "show", f"HEAD:{path_text}"],
            cwd=root,
            check=False,
            capture_output=True,
        )
        if committed.returncode != 0 or committed.stdout != target.read_bytes():
            raise PreRunAuthorizationError(f"pilot input differs from HEAD: {label}")


def _read_pinned_campaign_binaries(root: Path) -> tuple[dict[str, str], dict[str, Any]]:
    """Verify the environment snapshot's own digest and exact executable files."""
    environment_path = root / ENVIRONMENT_RELATIVE
    environment_bytes = environment_path.read_bytes()
    environment = _read_json_bytes(environment_bytes, "campaign environment snapshot")
    declared_digest = environment.get("manifest_sha256")
    digest_payload = dict(environment)
    digest_payload.pop("manifest_sha256", None)
    canonical = json.dumps(digest_payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    if declared_digest != sha256(canonical):
        raise PreRunAuthorizationError("campaign environment's embedded manifest hash is invalid")

    wrapper = environment.get("process_local_protocol_wrapper")
    wrapper_target = (root / CAMPAIGN_WRAPPER_RELATIVE).resolve()
    if not isinstance(wrapper, dict) or not isinstance(wrapper.get("path"), str):
        raise PreRunAuthorizationError("campaign environment is missing its process-local wrapper")
    recorded_wrapper_path = Path(wrapper["path"])
    if not recorded_wrapper_path.is_absolute():
        recorded_wrapper_path = root / recorded_wrapper_path
    if recorded_wrapper_path.resolve() != wrapper_target:
        raise PreRunAuthorizationError("campaign environment pins a different process-local wrapper")
    wrapper_hash = _require_digest(wrapper.get("sha256"), "campaign process-local wrapper hash")
    if not wrapper_target.is_file() or sha256(wrapper_target.read_bytes()) != wrapper_hash:
        raise PreRunAuthorizationError("campaign process-local wrapper is absent or changed")

    records = environment.get("campaign_executables", {})
    fields = {
        "gismo_mechanics": "gismo_campaign_mechanics_driver",
        "rust_h0_assembly": "rust_h0_assembly_driver",
        "frozen_rust_cli": "rust_cli",
    }
    verified: dict[str, str] = {}
    for name, field in fields.items():
        record = records.get(field)
        if not isinstance(record, dict) or not isinstance(record.get("path"), str):
            raise PreRunAuthorizationError(f"campaign environment is missing {field}")
        declared = _require_digest(record.get("sha256"), f"campaign {field} hash")
        binary_path = Path(record["path"])
        if not binary_path.is_file() or sha256(binary_path.read_bytes()) != declared:
            raise PreRunAuthorizationError(f"campaign executable {field} is absent or changed")
        verified[name] = declared
    return verified, environment


def _verify_oracle_environment(path: Path, versions: dict[str, str]) -> None:
    environment = _read_json_bytes(path.read_bytes(), "locked SciPy oracle environment")
    packages = environment.get("packages", {})
    if (
        environment.get("schema") != "fieldcraft_scipy_oracle_environment_v1"
        or environment.get("python_implementation") != "CPython"
        or environment.get("python_version") != versions.get("python")
        or packages.get("numpy") != versions.get("numpy")
        or packages.get("scipy") != versions.get("scipy")
        or environment.get("matches_protocol_observed_versions") is not True
    ):
        raise PreRunAuthorizationError("runtime does not match the frozen SciPy oracle environment")


def _global_control_coordinates(manifest: dict[str, Any]) -> Any:
    import numpy as np

    ndof = int(manifest["space"]["scalar_ndof"])
    coordinates = np.full((ndof, 3), np.nan, dtype=float)
    canonical = manifest["implementation_maps"]["rust"]
    local_maps = dict(zip(canonical["patch_order"], canonical["local_to_global_scalar"], strict=True))
    for cell in manifest["cells"]:
        scalar_ids = local_maps[cell["id"]]
        controls = np.asarray(cell["controls_homogeneous"], dtype=float)
        physical = controls[:, :3] / controls[:, 3, None]
        for local, scalar in enumerate(scalar_ids):
            if np.all(np.isfinite(coordinates[scalar])) and not np.allclose(
                coordinates[scalar], physical[local], atol=2e-14, rtol=2e-14
            ):
                raise PreRunAuthorizationError("canonical shared control coordinates disagree")
            coordinates[scalar] = physical[local]
    if not np.all(np.isfinite(coordinates)):
        raise PreRunAuthorizationError("canonical map has unassigned global control coordinates")
    return coordinates


def _solve_authorized_h0(
    manifest_path: Path,
    index_path: Path,
    manifest: dict[str, Any],
    quadrature_order: int,
) -> dict[str, Any]:
    """Use only the frozen independent SciPy implementation after authorization."""
    import numpy as np
    from scipy.sparse.linalg import MatrixRankWarning
    import warnings

    stiffness = reference.assemble_stiffness(manifest, 210000.0, 0.3, quadrature_order)
    load = reference.assemble_frozen_load(manifest, quadrature_order)
    fixed = reference.frozen_support_dofs(manifest)
    with warnings.catch_warnings():
        warnings.simplefilter("error", MatrixRankWarning)
        solution = reference.solve_reduced_system(stiffness, load.vector, fixed)
    displacement = solution.displacement
    reactions = np.asarray(stiffness @ displacement - load.vector, dtype=float)
    coordinates = _global_control_coordinates(manifest)
    reaction_vectors = reactions.reshape(-1, 3)
    support_reaction_vectors = np.zeros_like(reaction_vectors)
    fixed_mask = np.zeros(len(reactions), dtype=bool)
    fixed_mask[fixed] = True
    support_reaction_vectors.reshape(-1)[fixed_mask] = reactions[fixed_mask]
    reaction_resultant = np.sum(support_reaction_vectors, axis=0)
    reaction_moment = np.sum(np.cross(coordinates, support_reaction_vectors), axis=0)
    matrix_asymmetry = stiffness - stiffness.T
    symmetry_ratio = float(
        np.linalg.norm(matrix_asymmetry.data) / max(np.linalg.norm(stiffness.data), 1.0)
    )
    work = float(load.vector @ displacement)
    free = solution.free_dofs
    reduced_residual = stiffness[free][:, free] @ displacement[free] - load.vector[free]
    independent_residual_ratio = float(
        np.linalg.norm(reduced_residual) / max(np.linalg.norm(load.vector[free]), 1.0)
    )
    numeric = [
        solution.strain_energy,
        work,
        solution.residual_ratio,
        independent_residual_ratio,
        symmetry_ratio,
        *displacement.tolist(),
        *reactions.tolist(),
    ]
    if not all(math.isfinite(value) for value in numeric):
        raise PreRunAuthorizationError("SciPy h0 output contains a nonfinite value")

    matrix = stiffness.tocsr()
    return {
        "schema": "fieldcraft_scipy_h0_reference_v1",
        "case": "x64_y64",
        "level": 0,
        "quadrature_order": quadrature_order,
        "solver": "scipy.sparse.linalg.spsolve",
        "material": {"young_mpa": 210000.0, "poisson": 0.3},
        "manifest_sha256": sha256(manifest_path.read_bytes()),
        "manifest_index_sha256": sha256(index_path.read_bytes()),
        "scalar_dof_count": int(manifest["space"]["scalar_ndof"]),
        "vector_dof_count": int(stiffness.shape[0]),
        "matrix": {
            "format": "csr_zero_based",
            "row_count": int(stiffness.shape[0]),
            "column_count": int(stiffness.shape[1]),
            "nnz": int(matrix.nnz),
            "indptr": matrix.indptr.tolist(),
            "indices": matrix.indices.tolist(),
            "values": matrix.data.tolist(),
        },
        "rhs_interleaved_xyz": load.vector.tolist(),
        "displacement_interleaved_xyz": displacement.tolist(),
        "fixed_vector_dofs": fixed.tolist(),
        "free_vector_dofs": solution.free_dofs.tolist(),
        "reaction_interleaved_xyz": reactions.tolist(),
        "support_reaction_interleaved_xyz": support_reaction_vectors.ravel().tolist(),
        "reaction_resultant_n_xyz": reaction_resultant.tolist(),
        "reaction_moment_n_mm_xyz": reaction_moment.tolist(),
        "loaded_area_mm2": load.area,
        "applied_resultant_n_xyz": load.resultant.tolist(),
        "applied_moment_n_mm_xyz": load.moment.tolist(),
        "strain_energy_n_mm": solution.strain_energy,
        "external_work_n_mm": work,
        "solver_residual_ratio": solution.residual_ratio,
        "independent_reduced_residual_ratio": independent_residual_ratio,
        "matrix_symmetry_ratio": symmetry_ratio,
        "mechanics_solved": True,
    }


def run_authorized_reference(
    *,
    manifest_path: Path,
    sequence_path: Path,
    authorization_path: Path,
    quadrature_order: int,
    output_path: Path,
    invocation_argv: list[str] | None = None,
) -> dict[str, Any]:
    """Validate every authorization input before assembling or writing output."""
    root = ROOT
    _require_committed_inputs(root, authorization_path)
    if output_path.exists():
        raise PreRunAuthorizationError("refusing to overwrite an existing pilot result")
    frozen_manifest_path = root / MANIFEST_RELATIVE
    frozen_sequence_path = root / SEQUENCE_RELATIVE
    index_path = root / INDEX_RELATIVE
    gate_path = root / GATE_RELATIVE
    environment_path = root / ENVIRONMENT_RELATIVE
    oracle_environment_path = root / ORACLE_ENVIRONMENT_RELATIVE

    manifest_bytes = manifest_path.read_bytes()
    sequence_bytes = sequence_path.read_bytes()
    manifest, manifest_digest, sequence_digest = validate_frozen_bytes(
        manifest_bytes,
        sequence_bytes,
        quadrature_order,
        frozen_manifest_bytes=frozen_manifest_path.read_bytes(),
        frozen_sequence_bytes=frozen_sequence_path.read_bytes(),
        expected_manifest_sha256=MANIFEST_SHA256,
        expected_sequence_sha256=PILOT_SEQUENCE_SHA256,
    )
    if sha256(manifest_bytes) != MANIFEST_SHA256:
        raise PreRunAuthorizationError("manifest SHA-256 differs from the frozen h0 digest")
    if sha256(sequence_bytes) != PILOT_SEQUENCE_SHA256:
        raise PreRunAuthorizationError("pilot sequence SHA-256 differs from the frozen sequence")
    if sha256(index_path.read_bytes()) != MANIFEST_INDEX_SHA256:
        raise PreRunAuthorizationError("manifest index SHA-256 differs from the frozen index")

    gate = _read_json_bytes(gate_path.read_bytes(), "tracked pre-run gate")
    authorization_bytes = authorization_path.read_bytes()
    authorization = _read_json_bytes(authorization_bytes, "explicit pre-run authorization")
    current_hashes = _current_input_hashes(root)
    gate_campaign = gate.get("passed", {}).get("campaign_environment_snapshot", {})
    if gate_campaign.get("file_sha256") != current_hashes["campaign_environment"]:
        raise PreRunAuthorizationError("campaign environment file does not match the tracked gate")
    if sha256(oracle_environment_path.read_bytes()) != current_hashes["oracle_environment"]:
        raise PreRunAuthorizationError("oracle environment hash changed during validation")
    validate_authorization_record(
        authorization,
        gate,
        manifest_sha256=manifest_digest,
        sequence_sha256=sequence_digest,
        quadrature_order=quadrature_order,
        current_input_sha256=current_hashes,
    )
    actual_argv = list(sys.argv if invocation_argv is None else invocation_argv)
    validate_authorized_scipy_argv(
        authorization["commands"],
        quadrature_order,
        actual_argv,
    )
    verified_bundle_directories = _verify_authorized_bundle_directories(root, authorization)
    current_binaries, _environment = _read_pinned_campaign_binaries(root)
    validate_authorization_record(
        authorization,
        gate,
        manifest_sha256=manifest_digest,
        sequence_sha256=sequence_digest,
        quadrature_order=quadrature_order,
        current_input_sha256=current_hashes,
        current_binary_sha256=current_binaries,
    )
    versions = reference.verify_environment()
    _verify_oracle_environment(oracle_environment_path, versions)
    validated_manifest = structural_oracle.load_manifest(manifest_path, index_path)
    if validated_manifest != manifest:
        raise PreRunAuthorizationError("validated structural manifest changed during loading")

    _require_committed_inputs(root, authorization_path)
    latest_hashes = _current_input_hashes(root)
    if latest_hashes != current_hashes or authorization_path.read_bytes() != authorization_bytes:
        raise PreRunAuthorizationError("pilot inputs changed during pre-run validation")
    latest_binaries, _ = _read_pinned_campaign_binaries(root)
    if latest_binaries != current_binaries:
        raise PreRunAuthorizationError("campaign executable changed during pre-run validation")
    latest_bundle_directories = _verify_authorized_bundle_directories(root, authorization)
    if latest_bundle_directories != verified_bundle_directories:
        raise PreRunAuthorizationError("authorized G+Smo bundle directories changed during pre-run validation")

    result = _solve_authorized_h0(manifest_path, index_path, manifest, quadrature_order)
    result["pilot_sequence_sha256"] = sequence_digest
    result["authorization_record_sha256"] = sha256(authorization_bytes)
    # Keep the exact process argv that was checked against the committed pin.
    # argv[0] is included, matching the authorization command-vector contract.
    result["command_argv"] = actual_argv
    result["campaign_environment_sha256"] = current_hashes["campaign_environment"]
    result["oracle_environment_sha256"] = current_hashes["oracle_environment"]
    result["bundle_file_sha256"] = authorization["bundle_file_sha256"]
    result["verified_bundle_directories"] = verified_bundle_directories
    result["binary_sha256"] = authorization["binary_sha256"]
    result["source_revision"] = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=root, text=True
    ).strip()
    result["runner_sha256"] = sha256(Path(__file__).read_bytes())
    output_path.parent.mkdir(parents=True, exist_ok=True)
    serialized = json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{output_path.name}.", suffix=".tmp", dir=output_path.parent
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(serialized)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary_name, output_path)
    finally:
        Path(temporary_name).unlink(missing_ok=True)
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--sequence", type=Path, required=True)
    parser.add_argument("--authorization-record", type=Path, required=True)
    parser.add_argument("--quadrature-order", type=int, choices=ALLOWED_QUADRATURE_ORDERS, required=True)
    parser.add_argument("--output", type=Path, required=True)
    process_argv = list(sys.argv) if argv is None else [sys.argv[0], *argv]
    args = parser.parse_args(argv)
    result = run_authorized_reference(
        manifest_path=args.manifest,
        sequence_path=args.sequence,
        authorization_path=args.authorization_record,
        quadrature_order=args.quadrature_order,
        output_path=args.output,
        invocation_argv=process_argv,
    )
    print(
        json.dumps(
            {
                "status": "reference_solve_complete",
                "case": result["case"],
                "quadrature_order": result["quadrature_order"],
                "output": str(args.output),
                "mechanics_solved": True,
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except PreRunAuthorizationError as error:
        print(f"refused before/while SciPy reference execution: {error}", file=sys.stderr)
        raise SystemExit(2) from error
