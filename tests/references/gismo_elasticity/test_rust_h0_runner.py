"""Synthetic authorization tests for the pinned Rust h0 wrapper; no model runs."""

from __future__ import annotations

import json
import os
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

    context_files = (
        gate.SOURCE_MODEL_RELATIVE,
        gate.SOURCE_RECIPE_RELATIVE,
        gate.MECHANICAL_JOB_RELATIVE,
        gate.MANIFEST_RELATIVE,
        gate.SEQUENCE_RELATIVE,
        gate.INDEX_RELATIVE,
        gate.BOUNDARY_AUDIT_RELATIVE,
        gate.MAPPER_AUDIT_RELATIVE,
    )
    for relative in context_files:
        target = root / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes((ROOT / relative).read_bytes())

    model_path = root / gate.SOURCE_MODEL_RELATIVE
    recipe_path = root / gate.SOURCE_RECIPE_RELATIVE
    manifest_path = root / gate.MANIFEST_RELATIVE
    manifest_bytes = manifest_path.read_bytes()
    sequence_path = root / gate.SEQUENCE_RELATIVE
    sequence_bytes = sequence_path.read_bytes()
    index_path = root / gate.INDEX_RELATIVE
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
    assembly_output_path = output_path.with_name("rust-q16-assembly.json")
    job_override = output_path.with_name(f".{output_path.name}.q16.job.json")
    q32_output_path = output_path.with_name("rust-q32.json")
    q32_assembly_output_path = q32_output_path.with_name("rust-q32-assembly.json")
    q32_job_path = q32_output_path.with_name(f".{q32_output_path.name}.q32.job.json")
    rust_cli = executables["rust_cli"].resolve()
    assembly_driver = executables["rust_h0_assembly_driver"].resolve()
    model_abs = frozen["model"].resolve()
    manifest_abs = (root / gate.MANIFEST_RELATIVE).resolve()
    commands = {
        "scipy_q16": ["scipy-runner.py", "--quadrature-order", "16"],
        "scipy_q32": ["scipy-runner.py", "--quadrature-order", "32"],
        "rust_assembly_q16": [
            str(assembly_driver),
            str(manifest_abs),
            "q16",
            str(assembly_output_path.resolve()),
            frozen["sequence_sha"],
        ],
        "rust_assembly_q32": [
            str(assembly_driver),
            str(manifest_abs),
            "q32",
            str(q32_assembly_output_path.resolve()),
            frozen["sequence_sha"],
        ],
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
        "assembly_output": assembly_output_path,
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
        "assembly_driver": runtime["executables"]["rust_h0_assembly_driver"],
        "output": authorized["output"],
        "assembly_output": authorized["assembly_output"],
        "authorization": authorized["authorization"],
        "model": frozen["model"],
        "sequence": root / gate.SEQUENCE_RELATIVE,
    }


class RustH0RunnerAuthorizationTests(unittest.TestCase):
    def _run_and_assert_refusal(
        self,
        case,
        message: str,
        *,
        mutate_binary: bool = False,
        assembly_output=None,
        output=None,
        preserve_existing: Path | None = None,
    ):
        if mutate_binary:
            case["rust_cli"].write_bytes(b"replaced after pin")
        assembly_path = assembly_output or case["assembly_output"]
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
                assembly_output_path=assembly_path,
                output_path=result_path,
            )
        invoke.assert_not_called()
        for path in (assembly_path, result_path):
            if path == preserve_existing:
                self.assertTrue(path.exists())
            else:
                self.assertFalse(path.exists())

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

    def test_authorized_assembly_argv_mismatch_stops_before_subprocess(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            case = make_repository(Path(temporary))
            other_assembly = case["root"] / "synthetic-results/unapproved-assembly.json"
            self._run_and_assert_refusal(
                case,
                "argv does not match authorized rust_assembly_q16",
                assembly_output=other_assembly,
            )

    def test_synthetic_assembly_precedes_solve_and_receipt_pins_kf(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            case = make_repository(Path(temporary))
            assembly_bytes = json.dumps(
                {
                    "schema": "rust_gismo_fieldcraft_h0_assembly_v1",
                    "case": "x64_y64",
                    "level": 0,
                    "quadrature_order": 16,
                    "mechanics_solved": False,
                    "source_manifest_sha256": case["manifest_sha"],
                    "authorization_record_sha256": sha256(
                        case["authorization"].read_bytes()
                    ),
                    "matrix_offsets": [0, 1],
                    "matrix_columns": [0],
                    "matrix_block_values_row_major": [1.0],
                    "rhs_interleaved_xyz": [0.0, 0.0, 0.0],
                },
                sort_keys=True,
                separators=(",", ":"),
            ).encode()
            solve_bytes = b'{"schema":"synthetic_solve_result_v1"}'

            def synthetic_process(argv, cwd):
                self.assertEqual(cwd, case["root"])
                if Path(argv[0]) == case["assembly_driver"]:
                    case["assembly_output"].write_bytes(assembly_bytes)
                elif Path(argv[0]) == case["rust_cli"]:
                    case["output"].write_bytes(solve_bytes)
                else:
                    self.fail(f"unexpected authorized subprocess argv: {argv}")
                return subprocess.CompletedProcess(argv, 0)

            with (
                patch.object(rust_runner, "ROOT", case["root"]),
                patch.object(gate, "MANIFEST_SHA256", case["manifest_sha"]),
                patch.object(gate, "PILOT_SEQUENCE_SHA256", case["sequence_sha"]),
                patch.object(gate, "MANIFEST_INDEX_SHA256", case["index_sha"]),
                patch.object(gate, "MAPPER_AUDIT_SHA256", case["mapper_sha"]),
                patch.object(gate, "BOUNDARY_AUDIT_SHA256", case["boundary_sha"]),
                patch.dict(
                    "os.environ",
                    {
                        **rust_runner.REQUIRED_THREAD_CONTROLS,
                        "PATH": os.environ.get("PATH", ""),
                    },
                    clear=True,
                ),
                patch("os.sched_getaffinity", return_value={0}),
                patch.object(rust_runner, "_invoke_cli", side_effect=synthetic_process) as invoke,
            ):
                receipt = rust_runner.run_authorized_reference(
                    quadrature_order=16,
                    authorization_path=case["authorization"],
                    assembly_output_path=case["assembly_output"],
                    output_path=case["output"],
                )

            calls = invoke.call_args_list
            self.assertEqual(len(calls), 2)
            self.assertEqual(calls[0].args[0], receipt["assembly_command_argv"])
            self.assertEqual(calls[1].args[0], receipt["command_argv"])
            self.assertEqual(
                receipt["authorization_record_sha256"],
                sha256(case["authorization"].read_bytes()),
            )
            self.assertEqual(receipt["assembly_result_sha256"], sha256(assembly_bytes))
            self.assertEqual(receipt["result_sha256"], sha256(solve_bytes))
            self.assertFalse(receipt["assembly_mechanics_solved"])
            self.assertTrue(case["assembly_output"].is_file())
            self.assertTrue(case["output"].is_file())

    def test_gate_change_after_assembly_stops_before_solve_and_cleans_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            case = make_repository(Path(temporary))
            assembly_bytes = json.dumps(
                {
                    "schema": "rust_gismo_fieldcraft_h0_assembly_v1",
                    "case": "x64_y64",
                    "level": 0,
                    "quadrature_order": 16,
                    "mechanics_solved": False,
                    "source_manifest_sha256": case["manifest_sha"],
                    "authorization_record_sha256": sha256(
                        case["authorization"].read_bytes()
                    ),
                    "matrix_offsets": [0, 1],
                    "matrix_columns": [0],
                    "matrix_block_values_row_major": [1.0],
                    "rhs_interleaved_xyz": [0.0, 0.0, 0.0],
                },
                sort_keys=True,
                separators=(",", ":"),
            ).encode()
            gate_path = case["root"] / gate.GATE_RELATIVE

            def mutate_gate_after_assembly(argv, _cwd):
                case["assembly_output"].write_bytes(assembly_bytes)
                gate_path.write_bytes(gate_path.read_bytes() + b" ")
                return subprocess.CompletedProcess(argv, 0)

            with (
                patch.object(rust_runner, "ROOT", case["root"]),
                patch.object(gate, "MANIFEST_SHA256", case["manifest_sha"]),
                patch.object(gate, "PILOT_SEQUENCE_SHA256", case["sequence_sha"]),
                patch.object(gate, "MANIFEST_INDEX_SHA256", case["index_sha"]),
                patch.object(gate, "MAPPER_AUDIT_SHA256", case["mapper_sha"]),
                patch.object(gate, "BOUNDARY_AUDIT_SHA256", case["boundary_sha"]),
                patch.dict(
                    "os.environ",
                    {
                        **rust_runner.REQUIRED_THREAD_CONTROLS,
                        "PATH": os.environ.get("PATH", ""),
                    },
                    clear=True,
                ),
                patch("os.sched_getaffinity", return_value={0}),
                patch.object(
                    rust_runner, "_invoke_cli", side_effect=mutate_gate_after_assembly
                ) as invoke,
                self.assertRaisesRegex(
                    rust_runner.RustH0AuthorizationError,
                    "pilot input is dirty relative to HEAD: pre_run_gate",
                ),
            ):
                rust_runner.run_authorized_reference(
                    quadrature_order=16,
                    authorization_path=case["authorization"],
                    assembly_output_path=case["assembly_output"],
                    output_path=case["output"],
                )

            self.assertEqual(invoke.call_count, 1)
            self.assertFalse(case["assembly_output"].exists())
            self.assertFalse(case["output"].exists())

    def test_child_failure_cleans_partial_assembly_and_solve_outputs(self) -> None:
        for failed_stage in ("assembly", "solve"):
            with self.subTest(failed_stage=failed_stage), tempfile.TemporaryDirectory() as temporary:
                case = make_repository(Path(temporary))
                assembly_bytes = json.dumps(
                    {
                        "schema": "rust_gismo_fieldcraft_h0_assembly_v1",
                        "case": "x64_y64",
                        "level": 0,
                        "quadrature_order": 16,
                        "mechanics_solved": False,
                        "source_manifest_sha256": case["manifest_sha"],
                        "authorization_record_sha256": sha256(
                            case["authorization"].read_bytes()
                        ),
                        "matrix_offsets": [0, 1],
                        "matrix_columns": [0],
                        "matrix_block_values_row_major": [1.0],
                        "rhs_interleaved_xyz": [0.0, 0.0, 0.0],
                    },
                    sort_keys=True,
                    separators=(",", ":"),
                ).encode()

                def fail_child(argv, _cwd):
                    if Path(argv[0]) == case["assembly_driver"]:
                        case["assembly_output"].write_bytes(assembly_bytes)
                        status = 7 if failed_stage == "assembly" else 0
                    else:
                        case["output"].write_bytes(b"partial solve output")
                        status = 9
                    return subprocess.CompletedProcess(argv, status)

                expected_error = (
                    "pinned Rust h0 assembly exited"
                    if failed_stage == "assembly"
                    else "pinned Rust solve-job exited"
                )
                with (
                    patch.object(rust_runner, "ROOT", case["root"]),
                    patch.object(gate, "MANIFEST_SHA256", case["manifest_sha"]),
                    patch.object(gate, "PILOT_SEQUENCE_SHA256", case["sequence_sha"]),
                    patch.object(gate, "MANIFEST_INDEX_SHA256", case["index_sha"]),
                    patch.object(gate, "MAPPER_AUDIT_SHA256", case["mapper_sha"]),
                    patch.object(gate, "BOUNDARY_AUDIT_SHA256", case["boundary_sha"]),
                    patch.dict(
                        "os.environ",
                        {
                            **rust_runner.REQUIRED_THREAD_CONTROLS,
                            "PATH": os.environ.get("PATH", ""),
                        },
                        clear=True,
                    ),
                    patch("os.sched_getaffinity", return_value={0}),
                    patch.object(rust_runner, "_invoke_cli", side_effect=fail_child) as invoke,
                    self.assertRaisesRegex(
                        rust_runner.RustH0AuthorizationError, expected_error
                    ),
                ):
                    rust_runner.run_authorized_reference(
                        quadrature_order=16,
                        authorization_path=case["authorization"],
                        assembly_output_path=case["assembly_output"],
                        output_path=case["output"],
                    )

                self.assertEqual(invoke.call_count, 1 if failed_stage == "assembly" else 2)
                self.assertFalse(case["assembly_output"].exists())
                self.assertFalse(case["output"].exists())
                self.assertFalse(case["output"].with_name(".rust-q16.json.q16.job.json").exists())

    def test_existing_or_overlapping_outputs_refuse_before_subprocess(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            case = make_repository(Path(temporary))
            case["assembly_output"].parent.mkdir(parents=True, exist_ok=True)
            case["assembly_output"].write_bytes(b"keep existing assembly output")
            self._run_and_assert_refusal(
                case,
                "refusing to overwrite an existing Rust pilot result",
                preserve_existing=case["assembly_output"],
            )

        with tempfile.TemporaryDirectory() as temporary:
            case = make_repository(Path(temporary))
            case["output"].parent.mkdir(parents=True, exist_ok=True)
            case["output"].write_bytes(b"keep existing solve output")
            self._run_and_assert_refusal(
                case,
                "refusing to overwrite an existing Rust pilot result",
                preserve_existing=case["output"],
            )

        with tempfile.TemporaryDirectory() as temporary:
            case = make_repository(Path(temporary))
            self._run_and_assert_refusal(
                case,
                "Rust assembly and solve output paths overlap",
                output=case["assembly_output"],
            )

        with tempfile.TemporaryDirectory() as temporary:
            case = make_repository(Path(temporary))
            nested_output = case["assembly_output"].with_suffix("")
            self._run_and_assert_refusal(
                case,
                "Rust assembly and solve output paths overlap",
                assembly_output=nested_output,
                output=nested_output / "nested-result.json",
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

    def test_frozen_job_preparation_applies_audited_feature_and_order(self) -> None:
        raw = (ROOT / gate.MECHANICAL_JOB_RELATIVE).read_bytes()
        self.assertEqual(sha256(raw), rust_runner.MECHANICAL_JOB_SHA256)
        audit = json.loads((ROOT / gate.BOUNDARY_AUDIT_RELATIVE).read_bytes())
        effective_feature = audit["effective_selector"]["feature"]
        for order in gate.ALLOWED_QUADRATURE_ORDERS:
            changed = rust_runner._job_bytes_at_order(raw, order, root=ROOT)
            original_object = json.loads(raw)
            changed_object = json.loads(changed)
            expected = dict(original_object)
            expected["order"] = order
            for group in ("supports", "loads"):
                for record in expected[group]:
                    record["select"]["feature"] = effective_feature
            self.assertEqual(changed_object, expected)

    def test_frozen_job_preparation_refuses_selector_plane_drift(self) -> None:
        original = json.loads((ROOT / gate.MECHANICAL_JOB_RELATIVE).read_bytes())
        original["supports"][0]["select"]["plane"]["coordinate_mm"] += 1
        with self.assertRaisesRegex(
            rust_runner.RustH0AuthorizationError,
            "frozen mechanical job support plane differs from boundary audit",
        ):
            rust_runner._job_bytes_at_order(
                json.dumps(original).encode(), 16, root=ROOT
            )

    def test_frozen_job_preparation_refuses_tampered_selector_audit(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            _write_frozen_inputs(root)
            audit_path = root / gate.BOUNDARY_AUDIT_RELATIVE
            audit_path.write_bytes(audit_path.read_bytes() + b" ")
            job_path = root / gate.MECHANICAL_JOB_RELATIVE
            with self.assertRaisesRegex(
                rust_runner.RustH0AuthorizationError,
                "boundary-load audit differs from the frozen selector evidence",
            ):
                rust_runner._job_bytes_at_order(job_path.read_bytes(), 16, root=root)

    def test_audited_selector_refuses_source_face_feature_mismatch(self) -> None:
        audit = json.loads((ROOT / gate.BOUNDARY_AUDIT_RELATIVE).read_bytes())
        manifest = json.loads((ROOT / gate.MANIFEST_RELATIVE).read_bytes())
        model = json.loads((ROOT / gate.SOURCE_MODEL_RELATIVE).read_bytes())
        support = audit["entries"]["x64_y64_h0"]["support"]["faces"][0]
        target = next(
            face for face in model["design_faces"]
            if face["block"] == support["patch"] and face["side"] == support["side"]
        )
        target["feature"] = "tampered-feature"
        with self.assertRaisesRegex(
            rust_runner.RustH0AuthorizationError,
            "source model does not resolve every audited support face",
        ):
            rust_runner._audited_feature(audit, manifest, model, "support")

    def test_audited_selector_refuses_manifest_face_tag_mismatch(self) -> None:
        audit = json.loads((ROOT / gate.BOUNDARY_AUDIT_RELATIVE).read_bytes())
        manifest = json.loads((ROOT / gate.MANIFEST_RELATIVE).read_bytes())
        model = json.loads((ROOT / gate.SOURCE_MODEL_RELATIVE).read_bytes())
        support = audit["entries"]["x64_y64_h0"]["support"]["faces"][0]
        target = next(
            face for face in manifest["boundary_faces"]
            if face["patch"] == support["patch"] and face["side"] == support["side"]
        )
        target["plane_tags"] = []
        with self.assertRaisesRegex(
            rust_runner.RustH0AuthorizationError,
            "manifest and boundary audit disagree on support faces",
        ):
            rust_runner._audited_feature(audit, manifest, model, "support")


if __name__ == "__main__":
    unittest.main()
