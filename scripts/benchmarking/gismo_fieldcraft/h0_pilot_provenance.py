"""Authorization, bundle, runtime-pin and Rust-receipt checks for the h0 pilot."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any


class ProvenanceError(ValueError):
    """An output is not bound to the frozen h0 authorization and runtime."""


EXPECTED_GISMO = "0cf223f37f1ccb367dd7253937cee01c22ef881e"
EXPECTED_GSELASTICITY = "48967e96d7c38ec84df62f6cedae275c11a75570"
EXPECTED_COMMANDS = {
    "scipy_q16", "scipy_q32", "rust_q16", "rust_q32", "gismo_q16", "gismo_q32",
    "rust_assembly_q16", "rust_assembly_q32",
}
EXPECTED_BUNDLE_FILES = {
    "geometry.xml", "geometry-map.json", "analysis-map.json", "boundary-map.json",
    "source-manifest.json", "export-audit.json",
}
EXPECTED_EVIDENCE = {
    "all_pre_run_gates_passed", "q16_bundle_read_by_pinned_gismo", "q32_bundle_read_by_pinned_gismo",
    "gismo_mechanics_binary_pinned", "rust_h0_assembly_binary_pinned", "frozen_rust_cli_binary_pinned",
    "campaign_environment_refreshed_after_builds", "locked_scipy_environment_verified",
}
OUTPUT_BUNDLE_FIELDS = {
    "geometry.xml": "geometry_xml", "geometry-map.json": "geometry_map_json",
    "analysis-map.json": "analysis_map_json", "boundary-map.json": "boundary_map_json",
    "source-manifest.json": "source_manifest_json", "export-audit.json": "export_audit_json",
}


def sha256_bytes(contents: bytes) -> str:
    return hashlib.sha256(contents).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def read_json(path: Path, label: str) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ProvenanceError(f"cannot read {label} JSON at {path}: {error}") from error
    if not isinstance(value, dict):
        raise ProvenanceError(f"{label} must be a JSON object")
    return value


def comparator_digest(root: Path) -> str:
    files = (
        "scripts/benchmarking/gismo_fieldcraft/compare_h0_pilot.py",
        "scripts/benchmarking/gismo_fieldcraft/h0_pilot_cli.py",
        "scripts/benchmarking/gismo_fieldcraft/h0_pilot_matrices.py",
        "scripts/benchmarking/gismo_fieldcraft/h0_pilot_provenance.py",
    )
    digest = hashlib.sha256()
    for relative in files:
        digest.update(relative.encode("utf-8"))
        digest.update(b"\0")
        digest.update((root / relative).read_bytes())
        digest.update(b"\0")
    return digest.hexdigest()


def _validate_identity(auth: dict[str, Any], manifest_sha: str, sequence_sha: str) -> None:
    expected = {
        "schema": "fieldcraft_h0_pilot_authorization_v1", "status": "authorized",
        "fieldcraft_h0_pilot_authorized": True, "case": "x64_y64", "level": 0,
        "quadrature_orders": [16, 32], "manifest_sha256": manifest_sha,
        "pilot_sequence_sha256": sequence_sha,
    }
    if manifest_sha != "44bfb65d8ad672c1184cfa76a89df75db3b1d2d3a990f402aef477664d68be36":
        raise ProvenanceError("manifest bytes differ from the frozen h0 SHA")
    if sequence_sha != "f9d89b14589b066e0f74d2142a870811ad8c8e068922859641d5078091023d3b":
        raise ProvenanceError("pilot sequence bytes differ from the frozen SHA")
    for key, value in expected.items():
        if auth.get(key) != value:
            raise ProvenanceError(f"authorization.{key} does not match the frozen h0 pilot")
    commands = auth.get("commands")
    if not isinstance(commands, dict) or set(commands) != EXPECTED_COMMANDS:
        raise ProvenanceError("authorization.commands must pin the exact eight q16/q32 run commands")
    for name, argv in commands.items():
        if not isinstance(argv, list) or not argv or any(not isinstance(item, str) or not item for item in argv):
            raise ProvenanceError(f"authorization.commands.{name} is not a nonempty argv array")


def _validate_gate_and_environment(
    authorization: dict[str, Any], gate: dict[str, Any], environment: dict[str, Any],
    environment_sha: str,
) -> dict[str, str]:
    if gate.get("schema") != "fieldcraft_elasticity_pre_run_gate_status_v1" or gate.get("fieldcraft_solve_enabled") is not True:
        raise ProvenanceError("tracked pre-run gate is disabled or has the wrong schema")
    gate_env = gate.get("passed", {}).get("campaign_environment_snapshot", {})
    if gate_env.get("campaign_launch_allowed") is not True or gate_env.get("file_sha256") != environment_sha:
        raise ProvenanceError("pre-run gate does not authorize the current campaign environment")
    if environment.get("schema") != "fieldcraft_campaign_environment_v1":
        raise ProvenanceError("campaign environment schema is not frozen")
    sources = environment.get("pinned_sources", {})
    if sources.get("gismo", {}).get("head") != EXPECTED_GISMO:
        raise ProvenanceError("campaign environment G+Smo source pin is not the frozen SHA")
    if sources.get("gsElasticity", {}).get("head") != EXPECTED_GSELASTICITY:
        raise ProvenanceError("campaign environment gsElasticity source pin is not the frozen SHA")
    pins = authorization.get("binary_sha256", {})
    expected_binary_names = {"gismo_mechanics", "rust_h0_assembly", "frozen_rust_cli"}
    if not isinstance(pins, dict) or set(pins) != expected_binary_names:
        raise ProvenanceError("authorization.binary_sha256 must pin the three pilot executables")
    executables = environment.get("campaign_executables", {})
    environment_names = {
        "gismo_mechanics": "gismo_campaign_mechanics_driver",
        "rust_h0_assembly": "rust_h0_assembly_driver", "frozen_rust_cli": "rust_cli",
    }
    for pin_name, env_name in environment_names.items():
        record = executables.get(env_name)
        if not isinstance(record, dict) or record.get("sha256") != pins[pin_name]:
            raise ProvenanceError(f"campaign environment does not pin {env_name} to authorization")
        binary_path = record.get("path")
        if not isinstance(binary_path, str) or sha256_file(Path(binary_path)) != pins[pin_name]:
            raise ProvenanceError(f"campaign executable bytes do not match {env_name} authorization pin")
    return pins


def _validate_receipt(
    receipt: dict[str, Any], result_path: Path, result: dict[str, Any], order: int,
    assembly_path: Path, assembly: dict[str, Any], authorization: dict[str, Any],
    root: Path, binary_pins: dict[str, str], model_sha: str,
) -> dict[str, str]:
    if receipt.get("status") != "solved" or receipt.get("quadrature_order") != order:
        raise ProvenanceError(f"Rust q{order} runner receipt is not a solved q{order} receipt")
    if receipt.get("result_schema") != "solidcraft_mechanical_result_v1":
        raise ProvenanceError(f"Rust q{order} receipt has the wrong result schema")
    receipt_path = Path(str(receipt.get("result_path", ""))).resolve()
    actual_path = result_path.resolve()
    result_sha = sha256_file(result_path)
    if receipt_path != actual_path or receipt.get("result_sha256") != result_sha:
        raise ProvenanceError(f"Rust q{order} receipt does not hash-bind the supplied solve-job result")
    expected_argv = authorization["commands"][f"rust_q{order}"]
    if receipt.get("command_argv") != expected_argv:
        raise ProvenanceError(f"Rust q{order} receipt argv differs from the authorization")
    if not expected_argv or sha256_file(Path(expected_argv[0])) != binary_pins["frozen_rust_cli"]:
        raise ProvenanceError(f"Rust q{order} solve executable bytes differ from authorization")
    if receipt.get("model_sha256") != model_sha:
        raise ProvenanceError(f"Rust q{order} receipt model SHA differs from the frozen source model")
    import run_rust_h0_reference as rust_runner  # pylint: disable=import-outside-toplevel
    import run_scipy_h0_reference as gate_runner  # pylint: disable=import-outside-toplevel

    job_path = root / gate_runner.MECHANICAL_JOB_RELATIVE
    q_job = rust_runner._job_bytes_at_order(job_path.read_bytes(), order, root=root)
    if receipt.get("job_sha256") != sha256_bytes(q_job):
        raise ProvenanceError(f"Rust q{order} receipt job SHA differs from frozen q{order} job bytes")
    if result.get("schema") != receipt.get("result_schema"):
        raise ProvenanceError(f"Rust q{order} output schema differs from its runner receipt")
    bound_authorization = receipt.get("authorization_record_sha256")
    if bound_authorization != authorization["_sha256"]:
        raise ProvenanceError(f"Rust q{order} receipt references another authorization record")
    if read_json(result_path, f"Rust q{order} solve result") != result:
        raise ProvenanceError(f"Rust q{order} solve JSON differs from the receipt-hash-bound file")
    if receipt.get("assembly_result_schema") != "rust_gismo_fieldcraft_h0_assembly_v1":
        raise ProvenanceError(f"Rust q{order} receipt has the wrong K/F result schema")
    assembly_file = Path(str(receipt.get("assembly_result_path", ""))).resolve()
    if assembly_file != assembly_path.resolve() or receipt.get("assembly_result_sha256") != sha256_file(assembly_path):
        raise ProvenanceError(f"Rust q{order} receipt does not hash-bind the supplied K/F output")
    assembly_command = authorization["commands"][f"rust_assembly_q{order}"]
    if receipt.get("assembly_command_argv") != assembly_command:
        raise ProvenanceError(f"Rust q{order} K/F receipt argv differs from the authorization")
    if not assembly_command or sha256_file(Path(assembly_command[0])) != binary_pins["rust_h0_assembly"]:
        raise ProvenanceError(f"Rust q{order} assembly executable differs from authorization")
    if receipt.get("assembly_mechanics_solved") is not False or assembly.get("mechanics_solved") is not False:
        raise ProvenanceError(f"Rust q{order} K/F output is not explicitly assembly-only")
    if (assembly.get("quadrature_order") != order or assembly.get("case") != "x64_y64"
            or assembly.get("level") != 0
            or assembly.get("source_manifest_sha256") != authorization["manifest_sha256"]):
        raise ProvenanceError(f"Rust q{order} K/F output does not match the authorized case, order and manifest")
    if receipt.get("authorization_record_sha256") != assembly.get("authorization_record_sha256"):
        raise ProvenanceError(f"Rust q{order} K/F receipt and result have different authorization hashes")
    if read_json(assembly_path, f"Rust q{order} K/F result") != assembly:
        raise ProvenanceError(f"Rust q{order} K/F JSON differs from its receipt-hash-bound file")
    return {"result_sha256": result_sha, "receipt_sha256": receipt.get("_sha256", ""),
            "assembly_result_sha256": receipt["assembly_result_sha256"]}


def _validate_frozen_inputs(
    *, root: Path, authorization: dict[str, Any], gate_data: dict[str, Any],
    environment: dict[str, Any], environment_sha: str, sequence_sha: str,
    manifest_sha: str, manifest_path: Path, index_path: Path,
) -> tuple[dict[str, str], dict[str, str], dict[str, dict[str, str]]]:
    import run_scipy_h0_reference as gate_runner  # pylint: disable=import-outside-toplevel

    if root.resolve() == Path(__file__).resolve().parents[3]:
        try:
            gate_runner._require_committed_inputs(root, root / gate_runner.AUTHORIZATION_RELATIVE)
        except gate_runner.PreRunAuthorizationError as error:
            raise ProvenanceError(f"frozen committed-input gate rejected the pilot record: {error}") from error
    if (gate_data.get("frozen_protocol_commit") != gate_runner.PROTOCOL_COMMIT
            or gate_data.get("frozen_input_revision") != gate_runner.INPUT_REVISION
            or gate_data.get("pilot_sequence_sha256") != sequence_sha):
        raise ProvenanceError("pre-run gate does not identify the frozen protocol/input revision/sequence")
    evidence = authorization.get("evidence")
    if not isinstance(evidence, dict) or set(evidence) != EXPECTED_EVIDENCE or any(value is not True for value in evidence.values()):
        raise ProvenanceError("authorization evidence must contain exactly the eight passed pre-run checks")
    binary_pins = _validate_gate_and_environment(authorization, gate_data, environment, environment_sha)
    try:
        verified_binaries, _runtime_environment = gate_runner._read_pinned_campaign_binaries(root)
    except gate_runner.PreRunAuthorizationError as error:
        raise ProvenanceError(f"frozen runtime binary validator rejected the environment: {error}") from error
    if verified_binaries != binary_pins:
        raise ProvenanceError("frozen runtime binary validator disagrees with authorization pins")
    current_inputs = gate_runner._current_input_hashes(root)
    if sha256_file(index_path) != gate_runner.MANIFEST_INDEX_SHA256:
        raise ProvenanceError("manifest index SHA differs from the frozen h0 pin")
    current_inputs["pilot_comparator"] = comparator_digest(root)
    auth_inputs = authorization.get("input_sha256")
    if not isinstance(auth_inputs, dict) or set(auth_inputs) != set(current_inputs):
        raise ProvenanceError("authorization.input_sha256 must exactly cover tracked inputs plus pilot_comparator")
    for name, digest in current_inputs.items():
        if auth_inputs.get(name) != digest:
            raise ProvenanceError(f"authorization input pin mismatch: {name}")
    if auth_inputs.get("manifest") != manifest_sha or auth_inputs.get("pilot_sequence") != sequence_sha:
        raise ProvenanceError("authorization manifest/sequence pins differ from the loaded frozen inputs")
    runner_authorization = dict(authorization)
    runner_authorization["commands"] = {
        name: authorization["commands"][name] for name in gate_runner.REQUIRED_COMMANDS
    }
    try:
        for order in (16, 32):
            gate_runner.validate_authorization_record(
                runner_authorization, gate_data, manifest_sha256=manifest_sha,
                sequence_sha256=sequence_sha, quadrature_order=order,
                current_input_sha256=current_inputs, current_binary_sha256=binary_pins,
            )
    except gate_runner.PreRunAuthorizationError as error:
        raise ProvenanceError(f"frozen authorization validator rejected the pilot record: {error}") from error
    oracle_path = root / gate_runner.ORACLE_ENVIRONMENT_RELATIVE
    if auth_inputs.get("oracle_environment") != sha256_file(oracle_path):
        raise ProvenanceError("oracle environment bytes differ from the authorization")
    bundle_pins = authorization.get("bundle_file_sha256")
    if not isinstance(bundle_pins, dict) or set(bundle_pins) != {"q16", "q32"}:
        raise ProvenanceError("authorization must pin exactly q16 and q32 bundles")
    for order in (16, 32):
        bundle = bundle_pins[f"q{order}"]
        if not isinstance(bundle, dict) or set(bundle) != EXPECTED_BUNDLE_FILES:
            raise ProvenanceError(f"authorization q{order} bundle must pin all six frozen files")
    try:
        gate_runner._verify_authorized_bundle_directories(root, authorization)
    except gate_runner.PreRunAuthorizationError as error:
        raise ProvenanceError(f"frozen bundle validator rejected the pilot record: {error}") from error
    return binary_pins, auth_inputs, bundle_pins


def _validate_solver_output_pins(
    root: Path, records: dict[str, dict[int, dict[str, Any]]],
    result_paths: dict[str, dict[int, Path]], authorization_sha: str,
    environment_sha: str, sequence_sha: str, binary_pins: dict[str, str],
    bundle_pins: dict[str, dict[str, str]], auth_inputs: dict[str, str],
    authorization: dict[str, Any],
) -> None:
    import run_scipy_h0_reference as gate_runner  # pylint: disable=import-outside-toplevel

    for order in (16, 32):
        bundle = bundle_pins[f"q{order}"]
        scipy = records["scipy"][order]
        expected_scipy = {
            "authorization_record_sha256": authorization_sha,
            "campaign_environment_sha256": environment_sha,
            "oracle_environment_sha256": auth_inputs.get("oracle_environment"),
            "pilot_sequence_sha256": sequence_sha,
            "runner_sha256": auth_inputs.get("runner"),
            "bundle_file_sha256": bundle, "binary_sha256": binary_pins,
        }
        for field, expected in expected_scipy.items():
            if scipy.get(field) != expected:
                raise ProvenanceError(f"SciPy q{order} output {field} differs from authorization")
        try:
            gate_runner.validate_authorized_scipy_argv(
                authorization["commands"], order, scipy.get("command_argv")
            )
        except gate_runner.PreRunAuthorizationError as error:
            raise ProvenanceError(f"SciPy q{order} command argv is not authorized: {error}") from error
        assembly = records["rust_assembly"][order]
        if assembly.get("authorization_record_sha256") != authorization_sha:
            raise ProvenanceError(f"Rust assembly q{order} output references another authorization")
        gismo = records["gismo"][order]
        if gismo.get("binary_sha256") != binary_pins["gismo_mechanics"]:
            raise ProvenanceError(f"G+Smo q{order} binary SHA differs from authorization")
        if gismo.get("authorization_record_sha256") != authorization_sha:
            raise ProvenanceError(f"G+Smo q{order} output references another authorization record")
        if gismo.get("pilot_sequence_sha256") != sequence_sha:
            raise ProvenanceError(f"G+Smo q{order} output references another pilot sequence")
        if gismo.get("command_argv") != authorization["commands"][f"gismo_q{order}"]:
            raise ProvenanceError(f"G+Smo q{order} command argv differs from authorization")
        output_path = gismo.get("output_path")
        if not isinstance(output_path, str) or not output_path:
            raise ProvenanceError(f"G+Smo q{order} output path attestation is missing")
        recorded_output = Path(output_path)
        if not recorded_output.is_absolute():
            recorded_output = root / recorded_output
        if recorded_output.resolve() != result_paths["gismo"][order].resolve():
            raise ProvenanceError(f"G+Smo q{order} output path attestation differs from supplied result")
        if gismo.get("gismo_source_sha") != EXPECTED_GISMO or gismo.get("gselasticity_source_sha") != EXPECTED_GSELASTICITY:
            raise ProvenanceError(f"G+Smo q{order} source SHAs differ from frozen pins")
        expected_bundle = {OUTPUT_BUNDLE_FIELDS[key]: value for key, value in bundle.items()}
        if gismo.get("input_hashes") != expected_bundle:
            raise ProvenanceError(f"G+Smo q{order} consumed bundle hashes differ from authorization")


def _validate_receipt_set(
    *, authorization: dict[str, Any], root: Path, binary_pins: dict[str, str],
    auth_inputs: dict[str, str], result_paths: dict[str, dict[int, Path]],
    receipt_paths: dict[int, Path],
    records: dict[str, dict[int, dict[str, Any]]],
) -> dict[str, Any]:
    receipts: dict[str, Any] = {}
    for order in (16, 32):
        receipt_path = receipt_paths[order]
        rust_receipt = read_json(receipt_path, f"Rust q{order} runner receipt")
        rust_receipt["_sha256"] = sha256_file(receipt_path)
        receipts[f"q{order}"] = _validate_receipt(
            rust_receipt, result_paths["rust_solve"][order], records["rust_solve"][order], order,
            result_paths["rust_assembly"][order], records["rust_assembly"][order], authorization,
            root, binary_pins, auth_inputs["source_model"],
        )
    return receipts


def validate_provenance(
    *, root: Path, authorization_path: Path, gate_path: Path, environment_path: Path,
    sequence_path: Path, manifest_path: Path, index_path: Path, boundary_audit_path: Path,
    result_paths: dict[str, dict[int, Path]], receipt_paths: dict[int, Path],
    records: dict[str, dict[int, dict[str, Any]]],
) -> dict[str, Any]:
    """Validate tracked authorization pins and bind every post-run result to them."""
    authorization_bytes = authorization_path.read_bytes()
    authorization = read_json(authorization_path, "authorization")
    authorization_sha = sha256_bytes(authorization_bytes)
    authorization["_sha256"] = authorization_sha
    sequence_sha, manifest_sha = sha256_file(sequence_path), sha256_file(manifest_path)
    _validate_identity(authorization, manifest_sha, sequence_sha)
    gate_data = read_json(gate_path, "pre-run gate")
    environment = read_json(environment_path, "campaign environment")
    environment_sha = sha256_file(environment_path)
    pins, auth_inputs, bundles = _validate_frozen_inputs(
        root=root, authorization=authorization, gate_data=gate_data, environment=environment,
        environment_sha=environment_sha, sequence_sha=sequence_sha, manifest_sha=manifest_sha,
        manifest_path=manifest_path, index_path=index_path,
    )
    _validate_solver_output_pins(
        root, records, result_paths, authorization_sha, environment_sha, sequence_sha,
        pins, bundles, auth_inputs, authorization
    )
    receipt_hashes = _validate_receipt_set(
        authorization=authorization, root=root, binary_pins=pins, auth_inputs=auth_inputs,
        result_paths=result_paths, receipt_paths=receipt_paths, records=records,
    )
    boundary_sha = sha256_file(boundary_audit_path)
    if auth_inputs.get("boundary_load_audit") != boundary_sha:
        raise ProvenanceError("boundary-load audit SHA differs from authorization")
    return {
        "authorization_record_sha256": authorization_sha, "campaign_environment_sha256": environment_sha,
        "pilot_sequence_sha256": sequence_sha, "boundary_load_audit_sha256": boundary_sha,
        "binary_sha256": pins, "gismo_source_sha": EXPECTED_GISMO,
        "gselasticity_source_sha": EXPECTED_GSELASTICITY, "rust_solve_receipts": receipt_hashes,
        "authorization_command_keys": sorted(EXPECTED_COMMANDS),
        "limitations": [
            "G+Smo output must include authorization, sequence and argv attestations from the pinned runner.",
            "This report validates stored outputs only; it performs no assembly or solve.",
        ],
    }
