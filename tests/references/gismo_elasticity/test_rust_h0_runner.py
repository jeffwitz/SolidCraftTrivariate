"""Synthetic authorization tests for the pinned Rust h0 wrapper; no model runs."""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Any
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/benchmarking/gismo_fieldcraft"))

import run_scipy_h0_reference as gate  # noqa: E402
import run_rust_h0_reference as rust_runner  # noqa: E402


def sha256(data: bytes) -> str:
    return gate.sha256(data)


def _write_frozen_inputs(root: Path) -> dict[str, Any]:
    for label, relative in gate.TRACKED_INPUTS.items():
        target = root / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(f"synthetic frozen {label}\n".encode())

    model_path = root / gate.SOURCE_MODEL_RELATIVE
    recipe_path = root / gate.SOURCE_RECIPE_RELATIVE
    model_bytes = b"synthetic audited source model"
    recipe_bytes = b"synthetic source recipe"
    model_path.write_bytes(model_bytes)
    recipe_path.write_bytes(recipe_bytes)
    job_path = root / gate.MECHANICAL_JOB_RELATIVE
    job_path.write_bytes((ROOT / gate.MECHANICAL_JOB_RELATIVE).read_bytes())

    manifest_path = root / gate.MANIFEST_RELATIVE
    manifest = {
        "schema": gate.structural_oracle.SCHEMA,
        "case": "x64_y64",
        "frozen_protocol_commit": gate.PROTOCOL_COMMIT,
        "frozen_input_revision": gate.INPUT_REVISION,
        "space": {"level": 0},
        "source": {
            "model_path": gate.SOURCE_MODEL_RELATIVE.as_posix(),
            "model_sha256": sha256(model_bytes),
            "recipe_path": gate.SOURCE_RECIPE_RELATIVE.as_posix(),
            "recipe_sha256": sha256(recipe_bytes),
        },
    }
    manifest_bytes = json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode()
    manifest_path.write_bytes(manifest_bytes)
    sequence_path = root / gate.SEQUENCE_RELATIVE
    sequence_bytes = b"synthetic frozen sequence\n"
    sequence_path.write_bytes(sequence_bytes)
    index_path = root / gate.INDEX_RELATIVE
    index_path.write_bytes(b'{"synthetic":true}')
    return {
        "model": model_path,
        "manifest_sha": sha256(manifest_bytes),
        "sequence_sha": sha256(sequence_bytes),
        "index_sha": sha256(index_path.read_bytes()),
    }


def _write_campaign_runtime(root: Path, frozen: dict[str, Any]) -> dict[str, Any]:
    binary_dir = root / "external-binaries"
    binary_dir.mkdir()
    executables = {
        "gismo_campaign_mechanics_driver": binary_dir / "gismo-driver",
        "rust_h0_assembly_driver": binary_dir / "rust-assembly",
        "rust_cli": binary_dir / "solidcraft-trivariate",
    }
    executable_records = {}
    for name, path in executables.items():
        contents = f"synthetic executable {name}".encode()
        path.write_bytes(contents)
        path.chmod(0o755)
        executable_records[name] = {"path": str(path.resolve()), "sha256": sha256(contents)}

    wrapper_path = root / gate.CAMPAIGN_WRAPPER_RELATIVE
    wrapper_bytes = b"synthetic process-local campaign wrapper"
    wrapper_path.write_bytes(wrapper_bytes)
    environment = {
        "campaign_executables": executable_records,
        "process_local_protocol_wrapper": {
            "path": gate.CAMPAIGN_WRAPPER_RELATIVE.as_posix(),
            "sha256": sha256(wrapper_bytes),
            "thread_controls": dict(rust_runner.REQUIRED_THREAD_CONTROLS),
        },
        "cpu": {"highest_capacity_logical_cpu_ids": [0]},
    }
    canonical = json.dumps(environment, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    environment["manifest_sha256"] = sha256(canonical)
    environment_path = root / gate.ENVIRONMENT_RELATIVE
    environment_path.write_text(json.dumps(environment), encoding="utf-8")

    gate_data = {
        "schema": "fieldcraft_elasticity_pre_run_gate_status_v1",
        "frozen_protocol_commit": gate.PROTOCOL_COMMIT,
        "frozen_input_revision": gate.INPUT_REVISION,
        "pilot_sequence_sha256": frozen["sequence_sha"],
        "fieldcraft_solve_enabled": True,
        "passed": {
            "campaign_environment_snapshot": {
                "campaign_launch_allowed": True,
                "gismo_campaign_mechanics_binary_pinned": True,
                "file_sha256": sha256(environment_path.read_bytes()),
            }
        },
    }
    gate_path = root / gate.GATE_RELATIVE
    gate_path.write_text(json.dumps(gate_data), encoding="utf-8")
    (root / gate.ORACLE_ENVIRONMENT_RELATIVE).write_text(
        '{"synthetic":true}', encoding="utf-8"
    )
    return {"executables": executables, "executable_records": executable_records}


def _write_bundles(
    root: Path, current_hashes: dict[str, str], *, static_mismatch: bool
) -> tuple[dict[str, dict[str, str]], dict[str, list[str]]]:
    bundles: dict[str, dict[str, str]] = {}
    gismo_commands: dict[str, list[str]] = {}
    source_manifest_bytes = b'{"schema":"synthetic_source_manifest_v1"}'
    source_manifest_sha = sha256(source_manifest_bytes)
    for order in gate.ALLOWED_QUADRATURE_ORDERS:
        name = f"q{order}"
        bundle_dir = root / "external-bundles" / name
        bundle_dir.mkdir(parents=True)
        records = {}
        for filename in gate.REQUIRED_BUNDLE_FILES:
            if filename in {
                "geometry.xml",
                "geometry-map.json",
                "boundary-map.json",
            }:
                contents = f"synthetic invariant {filename}".encode()
            elif filename == "source-manifest.json":
                contents = source_manifest_bytes
            elif filename in {"analysis-map.json", "export-audit.json"}:
                quadrature = {
                    "family": "Gauss-Legendre",
                    "qA": 0,
                    "qB": order,
                    "requested_order": order,
                }
                payload = {
                    "source_manifest_sha256": source_manifest_sha,
                    "manifest_index_sha256": current_hashes["manifest_index"],
                    "quadrature_request": quadrature,
                }
                if filename == "export-audit.json":
                    payload["mechanics_assembled_or_solved"] = False
                contents = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
            else:
                raise AssertionError(f"unhandled synthetic bundle file {filename}")
            if static_mismatch and order == 32 and filename == "geometry-map.json":
                contents += b" changed only at q32"
            (bundle_dir / filename).write_bytes(contents)
            records[filename] = sha256(contents)
        bundles[name] = records
        gismo_commands[name] = ["gismo-driver", "pilot", "--bundle", str(bundle_dir.resolve())]
    return bundles, gismo_commands


def _write_authorization(
    root: Path,
    frozen: dict[str, Any],
    runtime: dict[str, Any],
    *,
    auth_binary_mismatch: bool,
    bundle_static_mismatch: bool,
) -> dict[str, Any]:
    executables = runtime["executables"]
    executable_records = runtime["executable_records"]
    current_hashes = gate._current_input_hashes(root)
    bundles, gismo_commands = _write_bundles(
        root, current_hashes, static_mismatch=bundle_static_mismatch
    )
    output_path = root / "synthetic-results/rust-q16.json"
    job_override = output_path.with_name(f".{output_path.name}.q16.job.json")
    q32_output_path = output_path.with_name("rust-q32.json")
    q32_job_path = q32_output_path.with_name(f".{q32_output_path.name}.q32.job.json")
    rust_cli = executables["rust_cli"].resolve()
    model_abs = frozen["model"].resolve()
    commands = {
        "scipy_q16": ["scipy-runner.py", "--quadrature-order", "16"],
        "scipy_q32": ["scipy-runner.py", "--quadrature-order", "32"],
        "rust_q16": [str(rust_cli), "solve-job", str(model_abs), str(job_override), str(output_path.resolve())],
        "rust_q32": [
            str(rust_cli),
            "solve-job",
            str(model_abs),
            str(q32_job_path.resolve()),
            str(q32_output_path.resolve()),
        ],
        "gismo_q16": gismo_commands["q16"],
        "gismo_q32": gismo_commands["q32"],
    }
    authorization = {
        "schema": gate.AUTHORIZATION_SCHEMA,
        "status": "authorized",
        "fieldcraft_h0_pilot_authorized": True,
        "case": "x64_y64",
        "level": 0,
        "quadrature_orders": [16, 32],
        "pilot_sequence_sha256": frozen["sequence_sha"],
        "manifest_sha256": frozen["manifest_sha"],
        "evidence": {key: True for key in gate.REQUIRED_EVIDENCE},
        "input_sha256": current_hashes,
        "binary_sha256": {
            "gismo_mechanics": executable_records["gismo_campaign_mechanics_driver"]["sha256"],
            "rust_h0_assembly": executable_records["rust_h0_assembly_driver"]["sha256"],
            "frozen_rust_cli": executable_records["rust_cli"]["sha256"],
        },
        "bundle_file_sha256": bundles,
        "commands": commands,
    }
    if auth_binary_mismatch:
        authorization["binary_sha256"]["frozen_rust_cli"] = "0" * 64
    authorization_path = root / gate.AUTHORIZATION_RELATIVE
    authorization_path.write_text(json.dumps(authorization), encoding="utf-8")
    return {
        "output": output_path,
        "authorization": authorization_path,
        "current_hashes": current_hashes,
    }


def make_repository(
    root: Path,
    *,
    auth_binary_mismatch: bool = False,
    bundle_static_mismatch: bool = False,
) -> dict[str, Path | dict]:
    frozen = _write_frozen_inputs(root)
    runtime = _write_campaign_runtime(root, frozen)
    authorized = _write_authorization(
        root,
        frozen,
        runtime,
        auth_binary_mismatch=auth_binary_mismatch,
        bundle_static_mismatch=bundle_static_mismatch,
    )

    subprocess.run(["git", "init", "-q"], cwd=root, check=True, capture_output=True)
    subprocess.run(["git", "config", "user.name", "Synthetic Rust Test"], cwd=root, check=True)
    subprocess.run(
        ["git", "config", "user.email", "synthetic-rust@example.invalid"], cwd=root, check=True
    )
    subprocess.run(["git", "add", "--all"], cwd=root, check=True)
    subprocess.run(
        ["git", "commit", "-q", "-m", "synthetic rust pilot inputs"],
        cwd=root,
        check=True,
        capture_output=True,
    )
    return {
        "root": root,
        "manifest_sha": frozen["manifest_sha"],
        "sequence_sha": frozen["sequence_sha"],
        "index_sha": frozen["index_sha"],
        "mapper_sha": authorized["current_hashes"]["gismo_mapper_audit"],
        "boundary_sha": authorized["current_hashes"]["boundary_load_audit"],
        "rust_cli": runtime["executables"]["rust_cli"],
        "output": authorized["output"],
        "authorization": authorized["authorization"],
        "model": frozen["model"],
        "sequence": root / gate.SEQUENCE_RELATIVE,
    }


class RustH0RunnerAuthorizationTests(unittest.TestCase):
    def _run_and_assert_refusal(self, case, message: str, *, mutate_binary: bool = False, output=None):
        if mutate_binary:
            case["rust_cli"].write_bytes(b"replaced after pin")
        result_path = output or case["output"]
        with (
            patch.object(rust_runner, "ROOT", case["root"]),
            patch.object(gate, "MANIFEST_SHA256", case["manifest_sha"]),
            patch.object(gate, "PILOT_SEQUENCE_SHA256", case["sequence_sha"]),
            patch.object(gate, "MANIFEST_INDEX_SHA256", case["index_sha"]),
            patch.object(gate, "MAPPER_AUDIT_SHA256", case["mapper_sha"]),
            patch.object(gate, "BOUNDARY_AUDIT_SHA256", case["boundary_sha"]),
            patch.object(rust_runner, "_invoke_cli") as invoke,
            self.assertRaisesRegex(rust_runner.RustH0AuthorizationError, message),
        ):
            rust_runner.run_authorized_reference(
                quadrature_order=16,
                authorization_path=case["authorization"],
                output_path=result_path,
            )
        invoke.assert_not_called()
        self.assertFalse(result_path.exists())

    def test_authorization_binary_pin_mismatch_stops_before_subprocess(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            case = make_repository(Path(temporary), auth_binary_mismatch=True)
            self._run_and_assert_refusal(case, "does not pin the current frozen_rust_cli binary")

    def test_authorized_argv_mismatch_stops_before_subprocess(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            case = make_repository(Path(temporary))
            other_output = case["root"] / "synthetic-results/unapproved.json"
            self._run_and_assert_refusal(
                case,
                "argv does not match authorized rust_q16",
                output=other_output,
            )

    def test_replaced_pinned_binary_stops_before_subprocess(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            case = make_repository(Path(temporary))
            self._run_and_assert_refusal(
                case,
                "campaign executable rust_cli is absent or changed",
                mutate_binary=True,
            )

    def test_q16_q32_geometry_maps_must_be_byte_identical(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            case = make_repository(Path(temporary), bundle_static_mismatch=True)
            self._run_and_assert_refusal(
                case,
                "q16 and q32 bundles differ in invariant geometry/source file: geometry-map.json",
            )

    def test_frozen_job_order_copy_changes_only_quadrature_order(self) -> None:
        raw = (ROOT / gate.MECHANICAL_JOB_RELATIVE).read_bytes()
        self.assertEqual(sha256(raw), rust_runner.MECHANICAL_JOB_SHA256)
        for order in gate.ALLOWED_QUADRATURE_ORDERS:
            changed = rust_runner._job_bytes_at_order(raw, order)
            original_object = json.loads(raw)
            changed_object = json.loads(changed)
            expected = dict(original_object)
            expected["order"] = order
            self.assertEqual(changed_object, expected)


if __name__ == "__main__":
    unittest.main()
