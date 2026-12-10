"""Synthetic authorization tests; none assembles or solves FieldCraft."""

from __future__ import annotations

import copy
import hashlib
import json
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "scripts/benchmarking/gismo_fieldcraft"))

import run_scipy_h0_reference as runner  # noqa: E402


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def synthetic_manifest(source_model_sha: str = "a" * 64, source_recipe_sha: str = "b" * 64) -> bytes:
    return json.dumps(
        {
            "schema": "fieldcraft_rational_q2_c0_manifest_v1",
            "case": "x64_y64",
            "frozen_protocol_commit": runner.PROTOCOL_COMMIT,
            "frozen_input_revision": runner.INPUT_REVISION,
            "source": {
                "model_path": runner.SOURCE_MODEL_RELATIVE.as_posix(),
                "model_sha256": source_model_sha,
                "recipe_path": runner.SOURCE_RECIPE_RELATIVE.as_posix(),
                "recipe_sha256": source_recipe_sha,
            },
            "space": {"level": 0},
        },
        sort_keys=True,
        separators=(",", ":"),
    ).encode()


def gate_fixture(sequence_sha: str, env_sha: str) -> dict:
    return {
        "schema": "fieldcraft_elasticity_pre_run_gate_status_v1",
        "frozen_protocol_commit": runner.PROTOCOL_COMMIT,
        "frozen_input_revision": runner.INPUT_REVISION,
        "pilot_sequence_sha256": sequence_sha,
        "fieldcraft_solve_enabled": True,
        "passed": {
            "campaign_environment_snapshot": {
                "campaign_launch_allowed": True,
                "gismo_campaign_mechanics_binary_pinned": True,
                "file_sha256": env_sha,
            }
        },
    }


def synthetic_hashes(
    manifest_sha: str,
    sequence_sha: str,
    env_sha: str = "c" * 64,
    oracle_env_sha: str = "d" * 64,
) -> dict[str, str]:
    hashes = {name: "f" * 64 for name in runner.TRACKED_INPUTS}
    gate_bytes = json.dumps(
        gate_fixture(sequence_sha, env_sha), sort_keys=True, separators=(",", ":")
    ).encode()
    hashes.update(
        {
            "manifest": manifest_sha,
            "pilot_sequence": sequence_sha,
            "manifest_index": runner.MANIFEST_INDEX_SHA256,
            "pre_run_gate": digest(gate_bytes),
            "campaign_environment": env_sha,
            "oracle_environment": oracle_env_sha,
            "gismo_mapper_audit": runner.MAPPER_AUDIT_SHA256,
            "boundary_load_audit": runner.BOUNDARY_AUDIT_SHA256,
        }
    )
    return hashes


def authorization_fixture(manifest_sha: str, sequence_sha: str, current_hashes: dict[str, str]):
    binaries = {
        "gismo_mechanics": "1" * 64,
        "rust_h0_assembly": "2" * 64,
        "frozen_rust_cli": "3" * 64,
    }
    bundles = {
        f"q{order}": {name: str(order % 10) * 64 for name in runner.REQUIRED_BUNDLE_FILES}
        for order in runner.ALLOWED_QUADRATURE_ORDERS
    }
    authorization = {
        "schema": runner.AUTHORIZATION_SCHEMA,
        "status": "authorized",
        "fieldcraft_h0_pilot_authorized": True,
        "case": "x64_y64",
        "level": 0,
        "quadrature_orders": [16, 32],
        "pilot_sequence_sha256": sequence_sha,
        "manifest_sha256": manifest_sha,
        "input_sha256": dict(current_hashes),
        "binary_sha256": binaries,
        "bundle_file_sha256": bundles,
        "evidence": {key: True for key in runner.REQUIRED_EVIDENCE},
        "commands": {key: ["synthetic", "command", key] for key in runner.REQUIRED_COMMANDS},
    }
    gate = gate_fixture(sequence_sha, current_hashes["campaign_environment"])
    return authorization, gate


def synthetic_git_repository(root: Path) -> tuple[Path, Path, Path, Path]:
    """Create a committed, synthetic pre-run input tree; no model is solved."""
    sequence_bytes = b"synthetic frozen q16/q32 procedure\n"
    for label, relative in runner.TRACKED_INPUTS.items():
        target = root / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(f"synthetic {label}\n".encode())

    model_path = root / runner.SOURCE_MODEL_RELATIVE
    recipe_path = root / runner.SOURCE_RECIPE_RELATIVE
    model_bytes = b"synthetic source model"
    recipe_bytes = b"synthetic source recipe"
    model_path.write_bytes(model_bytes)
    recipe_path.write_bytes(recipe_bytes)
    manifest_bytes = synthetic_manifest(digest(model_bytes), digest(recipe_bytes))

    manifest_path = root / runner.MANIFEST_RELATIVE
    sequence_path = root / runner.SEQUENCE_RELATIVE
    manifest_path.write_bytes(manifest_bytes)
    sequence_path.write_bytes(sequence_bytes)
    index_path = root / runner.INDEX_RELATIVE
    index_path.write_bytes(b'{"synthetic":true}')
    environment_path = root / runner.ENVIRONMENT_RELATIVE
    environment_path.write_bytes(b"synthetic campaign environment")
    oracle_environment_path = root / runner.ORACLE_ENVIRONMENT_RELATIVE
    oracle_environment_path.write_bytes(b"synthetic oracle environment")

    gate = {
        "schema": "fieldcraft_elasticity_pre_run_gate_status_v1",
        "frozen_protocol_commit": runner.PROTOCOL_COMMIT,
        "frozen_input_revision": runner.INPUT_REVISION,
        "pilot_sequence_sha256": digest(sequence_bytes),
        "fieldcraft_solve_enabled": False,
        "passed": {
            "campaign_environment_snapshot": {
                "file_sha256": digest(environment_path.read_bytes()),
                "campaign_launch_allowed": False,
                "gismo_campaign_mechanics_binary_pinned": False,
            }
        },
    }
    (root / runner.GATE_RELATIVE).write_text(json.dumps(gate), encoding="utf-8")
    authorization_path = root / runner.AUTHORIZATION_RELATIVE
    authorization_path.parent.mkdir(parents=True, exist_ok=True)
    authorization_path.write_text("{}", encoding="utf-8")

    subprocess.run(["git", "init", "-q"], cwd=root, check=True, capture_output=True)
    subprocess.run(["git", "config", "user.name", "Synthetic Test"], cwd=root, check=True)
    subprocess.run(
        ["git", "config", "user.email", "synthetic@example.invalid"], cwd=root, check=True
    )
    subprocess.run(["git", "add", "--all"], cwd=root, check=True)
    subprocess.run(
        ["git", "commit", "-q", "-m", "synthetic frozen inputs"],
        cwd=root,
        check=True,
        capture_output=True,
    )
    output_path = root / "synthetic-results/q16.json"
    return manifest_path, sequence_path, authorization_path, output_path


def synthetic_bundle_bytes(
    order: int, filename: str, source_digest: str, index_digest: str
) -> bytes:
    if filename in {
        "geometry.xml",
        "geometry-map.json",
        "boundary-map.json",
    }:
        return f"synthetic invariant {filename}".encode()
    if filename == "source-manifest.json":
        return b'{"schema":"synthetic_source_manifest_v1"}'
    quadrature = {"family": "Gauss-Legendre", "qA": 0, "qB": order, "requested_order": order}
    payload = {
        "source_manifest_sha256": source_digest,
        "manifest_index_sha256": index_digest,
        "quadrature_request": quadrature,
    }
    if filename == "analysis-map.json":
        return json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    payload["mechanics_assembled_or_solved"] = False
    return json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()


def authorize_synthetic_repository(root: Path, authorized_argv: list[str]) -> None:
    manifest_path = root / runner.MANIFEST_RELATIVE
    sequence_path = root / runner.SEQUENCE_RELATIVE
    environment_path = root / runner.ENVIRONMENT_RELATIVE
    gate = gate_fixture(digest(sequence_path.read_bytes()), digest(environment_path.read_bytes()))
    gate_path = root / runner.GATE_RELATIVE
    gate_path.write_text(
        json.dumps(gate, sort_keys=True, separators=(",", ":")), encoding="utf-8"
    )
    current_hashes = runner._current_input_hashes(root)
    authorization, _ = authorization_fixture(
        digest(manifest_path.read_bytes()), digest(sequence_path.read_bytes()), current_hashes
    )
    authorization["commands"]["scipy_q16"] = authorized_argv
    for order in runner.ALLOWED_QUADRATURE_ORDERS:
        bundle_name = f"q{order}"
        bundle_directory = root / "synthetic-bundles" / bundle_name
        bundle_directory.mkdir(parents=True, exist_ok=True)
        file_hashes = {}
        for filename in runner.REQUIRED_BUNDLE_FILES:
            contents = synthetic_bundle_bytes(
                order,
                filename,
                digest(b'{"schema":"synthetic_source_manifest_v1"}'),
                current_hashes["manifest_index"],
            )
            (bundle_directory / filename).write_bytes(contents)
            file_hashes[filename] = digest(contents)
        authorization["bundle_file_sha256"][bundle_name] = file_hashes
        authorization["commands"][f"gismo_{bundle_name}"] = [
            "gismo-driver",
            "pilot",
            "--bundle",
            str(bundle_directory),
        ]
    (root / runner.AUTHORIZATION_RELATIVE).write_text(
        json.dumps(authorization, sort_keys=True, separators=(",", ":")), encoding="utf-8"
    )
    subprocess.run(["git", "add", "--all"], cwd=root, check=True)
    subprocess.run(
        ["git", "commit", "-q", "-m", "synthetic pilot authorization"],
        cwd=root,
        check=True,
        capture_output=True,
    )


class ScipyH0RunnerAuthorizationTests(unittest.TestCase):
    def test_exact_shared_command_keys_include_rust_assembly(self) -> None:
        self.assertEqual(
            runner.REQUIRED_COMMANDS,
            (
                "scipy_q16",
                "scipy_q32",
                "rust_assembly_q16",
                "rust_assembly_q32",
                "rust_q16",
                "rust_q32",
                "gismo_q16",
                "gismo_q32",
            ),
        )

    def test_shared_tracked_input_key_path_map_is_exact(self) -> None:
        expected = {
            "manifest": "tests/references/gismo_elasticity/manifests/fieldcraft_x64_y64_h0.json",
            "manifest_index": "tests/references/gismo_elasticity/manifests/index.json",
            "pilot_sequence": "docs/results/rust-gismo-fieldcraft-h0-pilot-sequence.md",
            "pre_run_gate": "tests/references/gismo_elasticity/fieldcraft_pre_run_gate_status.json",
            "campaign_environment": "tests/references/gismo_elasticity/campaign_environment.json",
            "oracle_environment": "tests/references/gismo_elasticity/oracle_environment.json",
            "gismo_mapper_audit": "tests/references/gismo_elasticity/gismo_mapper_audit.json",
            "boundary_load_audit": "tests/references/gismo_elasticity/boundary_load_audit.json",
            "scipy_oracle": "tests/references/gismo_elasticity/scipy_oracle.py",
            "structural_oracle": "tests/references/gismo_elasticity/oracle.py",
            "oracle_lock": "tests/references/gismo_elasticity/requirements-oracle.lock",
            "python_version": "tests/references/gismo_elasticity/python-version.txt",
            "pilot_protocol": "docs/results/rust-gismo-fieldcraft-elasticity-protocol.md",
            "campaign_capture_script": "scripts/benchmarking/gismo_fieldcraft/campaign_environment.py",
            "runner": "scripts/benchmarking/gismo_fieldcraft/run_scipy_h0_reference.py",
            "rust_runner": "scripts/benchmarking/gismo_fieldcraft/run_rust_h0_reference.py",
            "mechanical_job": "tests/references/mechanical_jobs/fieldcraft_bracket_hex_pa5.json",
            "source_model": "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json",
            "source_recipe": "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.recipe.json",
            "campaign_wrapper": "scripts/benchmarking/gismo_fieldcraft/with_campaign_environment.py",
            "rust_h0_assembly_source": "examples/gismo_fieldcraft_h0_assembly.rs",
            "gismo_validator_source": "tools/gismo/fieldcraft_elasticity.cpp",
            "gismo_solver_source": "tools/gismo/fieldcraft_elasticity_solver.cpp",
            "gismo_internal_header": "tools/gismo/fieldcraft_elasticity_internal.hpp",
            "gismo_cmake": "tools/gismo/CMakeLists.txt",
            "gismo_pilot_authorization_source": "tools/gismo/fieldcraft_pilot_authorization.cpp",
            "bundle_converter": "scripts/benchmarking/gismo_fieldcraft/export_h0_bundle.py",
            "campaign_environment_support": "scripts/benchmarking/gismo_fieldcraft/campaign_environment_support.py",
            "pilot_comparator": "scripts/benchmarking/gismo_fieldcraft/compare_h0_pilot.py",
            "pilot_comparator_cli": "scripts/benchmarking/gismo_fieldcraft/h0_pilot_cli.py",
            "pilot_comparator_matrices": "scripts/benchmarking/gismo_fieldcraft/h0_pilot_matrices.py",
            "pilot_comparator_provenance": "scripts/benchmarking/gismo_fieldcraft/h0_pilot_provenance.py",
        }
        self.assertEqual(
            {name: path.as_posix() for name, path in runner.TRACKED_INPUTS.items()}, expected
        )
        self.assertEqual(len(expected), 32)

    def test_rust_and_gismo_authorizers_pin_the_same_input_map(self) -> None:
        root = Path(__file__).resolve().parents[3]
        rust_source = (root / "examples/gismo_fieldcraft_h0_assembly.rs").read_text()
        rust_table = rust_source.split("const PILOT_INPUTS:", 1)[1].split("\n];", 1)[0]
        rust_pairs = re.findall(
            r'\(\s*"([^"]+)"\s*,\s*"([^"]+)"\s*,?\s*\)', rust_table
        )

        gismo_source = (root / "tools/gismo/fieldcraft_pilot_authorization.cpp").read_text()
        gismo_table = gismo_source.split("kPinnedInputs = {{", 1)[1].split("\n}};", 1)[0]
        gismo_pairs = re.findall(r'\{\s*"([^"]+)"\s*,\s*"([^"]+)"\s*\}', gismo_table)

        expected = {name: path.as_posix() for name, path in runner.TRACKED_INPUTS.items()}
        self.assertEqual(len(rust_pairs), len(expected))
        self.assertEqual(len(gismo_pairs), len(expected))
        self.assertEqual(dict(rust_pairs), expected)
        self.assertEqual(dict(gismo_pairs), expected)

    def test_synthetic_frozen_input_guard_accepts_only_q16_and_q32(self) -> None:
        manifest_bytes = synthetic_manifest()
        sequence_bytes = b"synthetic frozen q16/q32 procedure\n"
        manifest, actual_manifest_sha, actual_sequence_sha = runner.validate_frozen_bytes(
            manifest_bytes,
            sequence_bytes,
            16,
            frozen_manifest_bytes=manifest_bytes,
            frozen_sequence_bytes=sequence_bytes,
            expected_manifest_sha256=digest(manifest_bytes),
            expected_sequence_sha256=digest(sequence_bytes),
        )
        self.assertEqual(manifest["case"], "x64_y64")
        self.assertEqual(actual_manifest_sha, digest(manifest_bytes))
        self.assertEqual(actual_sequence_sha, digest(sequence_bytes))
        with self.assertRaisesRegex(runner.PreRunAuthorizationError, "q16 and q32"):
            runner.validate_frozen_bytes(
                manifest_bytes,
                sequence_bytes,
                8,
                frozen_manifest_bytes=manifest_bytes,
                frozen_sequence_bytes=sequence_bytes,
                expected_manifest_sha256=digest(manifest_bytes),
                expected_sequence_sha256=digest(sequence_bytes),
            )

    def test_synthetic_frozen_input_guard_rejects_changed_sequence_and_manifest(self) -> None:
        manifest_bytes = synthetic_manifest()
        sequence_bytes = b"synthetic frozen q16/q32 procedure\n"
        with self.assertRaisesRegex(runner.PreRunAuthorizationError, "manifest is not"):
            runner.validate_frozen_bytes(
                manifest_bytes + b" ",
                sequence_bytes,
                16,
                frozen_manifest_bytes=manifest_bytes,
                frozen_sequence_bytes=sequence_bytes,
                expected_manifest_sha256=digest(manifest_bytes),
                expected_sequence_sha256=digest(sequence_bytes),
            )
        with self.assertRaisesRegex(runner.PreRunAuthorizationError, "pilot sequence is not"):
            runner.validate_frozen_bytes(
                manifest_bytes,
                sequence_bytes + b"changed",
                32,
                frozen_manifest_bytes=manifest_bytes,
                frozen_sequence_bytes=sequence_bytes,
                expected_manifest_sha256=digest(manifest_bytes),
                expected_sequence_sha256=digest(sequence_bytes),
            )

    def test_synthetic_explicit_authorization_record_passes_pure_gate(self) -> None:
        manifest_sha = "a" * 64
        sequence_sha = "b" * 64
        current_hashes = synthetic_hashes(manifest_sha, sequence_sha)
        authorization, gate = authorization_fixture(manifest_sha, sequence_sha, current_hashes)
        runner.validate_authorization_record(
            authorization,
            gate,
            manifest_sha256=manifest_sha,
            sequence_sha256=sequence_sha,
            quadrature_order=32,
            current_input_sha256=current_hashes,
            current_binary_sha256={
                "gismo_mechanics": "1" * 64,
                "rust_h0_assembly": "2" * 64,
                "frozen_rust_cli": "3" * 64,
            },
        )

    def test_synthetic_gate_refuses_missing_external_reader_evidence(self) -> None:
        manifest_sha = "a" * 64
        sequence_sha = "b" * 64
        current_hashes = synthetic_hashes(manifest_sha, sequence_sha)
        authorization, gate = authorization_fixture(manifest_sha, sequence_sha, current_hashes)
        authorization["evidence"]["q16_bundle_read_by_pinned_gismo"] = False
        with self.assertRaisesRegex(runner.PreRunAuthorizationError, "q16_bundle_read"):
            runner.validate_authorization_record(
                authorization,
                gate,
                manifest_sha256=manifest_sha,
                sequence_sha256=sequence_sha,
                quadrature_order=16,
                current_input_sha256=current_hashes,
                current_binary_sha256={
                    "gismo_mechanics": "1" * 64,
                    "rust_h0_assembly": "2" * 64,
                    "frozen_rust_cli": "3" * 64,
                },
            )

    def test_synthetic_authorization_requires_exact_evidence_keys(self) -> None:
        manifest_sha = "a" * 64
        sequence_sha = "b" * 64
        current_hashes = synthetic_hashes(manifest_sha, sequence_sha)
        authorization, gate = authorization_fixture(manifest_sha, sequence_sha, current_hashes)
        for mutation in ("missing", "extra"):
            corrupted = copy.deepcopy(authorization)
            if mutation == "missing":
                corrupted["evidence"].pop(next(iter(corrupted["evidence"])))
            else:
                corrupted["evidence"]["unfrozen_extra"] = True
            with self.subTest(mutation=mutation), self.assertRaisesRegex(
                runner.PreRunAuthorizationError, "exactly the eight required keys"
            ):
                runner.validate_authorization_record(
                    corrupted,
                    gate,
                    manifest_sha256=manifest_sha,
                    sequence_sha256=sequence_sha,
                    quadrature_order=16,
                    current_input_sha256=current_hashes,
                )

    def test_synthetic_gate_refuses_changed_sequence_manifest_or_campaign_hash(self) -> None:
        manifest_sha = "a" * 64
        sequence_sha = "b" * 64
        current_hashes = synthetic_hashes(manifest_sha, sequence_sha)
        authorization, gate = authorization_fixture(manifest_sha, sequence_sha, current_hashes)
        for target in ("pilot_sequence_sha256", "manifest_sha256"):
            corrupted = copy.deepcopy(authorization)
            corrupted[target] = "e" * 64
            with self.subTest(target=target), self.assertRaises(runner.PreRunAuthorizationError):
                runner.validate_authorization_record(
                    corrupted,
                    gate,
                    manifest_sha256=manifest_sha,
                    sequence_sha256=sequence_sha,
                    quadrature_order=16,
                    current_input_sha256=current_hashes,
                    current_binary_sha256={
                        "gismo_mechanics": "1" * 64,
                        "rust_h0_assembly": "2" * 64,
                        "frozen_rust_cli": "3" * 64,
                    },
                )
        with self.assertRaisesRegex(runner.PreRunAuthorizationError, "environment"):
            runner.validate_authorization_record(
                authorization,
                gate,
                manifest_sha256=manifest_sha,
                sequence_sha256=sequence_sha,
                quadrature_order=16,
                current_input_sha256=synthetic_hashes(
                    manifest_sha, sequence_sha, env_sha="9" * 64
                ),
                current_binary_sha256={
                    "gismo_mechanics": "1" * 64,
                    "rust_h0_assembly": "2" * 64,
                    "frozen_rust_cli": "3" * 64,
                },
            )

    def test_synthetic_authorization_refuses_replaced_binary(self) -> None:
        manifest_sha = "a" * 64
        sequence_sha = "b" * 64
        current_hashes = synthetic_hashes(manifest_sha, sequence_sha)
        authorization, gate = authorization_fixture(manifest_sha, sequence_sha, current_hashes)
        with self.assertRaisesRegex(runner.PreRunAuthorizationError, "current gismo_mechanics"):
            runner.validate_authorization_record(
                authorization,
                gate,
                manifest_sha256=manifest_sha,
                sequence_sha256=sequence_sha,
                quadrature_order=16,
                current_input_sha256=current_hashes,
                current_binary_sha256={
                    "gismo_mechanics": "9" * 64,
                    "rust_h0_assembly": "2" * 64,
                    "frozen_rust_cli": "3" * 64,
                },
            )

    def test_synthetic_authorization_pins_gate_and_all_six_q16_q32_bundle_files(self) -> None:
        manifest_sha = "a" * 64
        sequence_sha = "b" * 64
        current_hashes = synthetic_hashes(manifest_sha, sequence_sha)
        authorization, gate = authorization_fixture(manifest_sha, sequence_sha, current_hashes)
        runner.validate_authorization_record(
            authorization,
            gate,
            manifest_sha256=manifest_sha,
            sequence_sha256=sequence_sha,
            quadrature_order=16,
            current_input_sha256=current_hashes,
        )

        bad_gate_pin = copy.deepcopy(authorization)
        bad_gate_pin["input_sha256"]["pre_run_gate"] = "0" * 64
        with self.assertRaisesRegex(runner.PreRunAuthorizationError, "pre_run_gate file"):
            runner.validate_authorization_record(
                bad_gate_pin,
                gate,
                manifest_sha256=manifest_sha,
                sequence_sha256=sequence_sha,
                quadrature_order=16,
                current_input_sha256=current_hashes,
            )

        for field in ("commands", "input_sha256"):
            for mutation in ("missing", "extra"):
                corrupted = copy.deepcopy(authorization)
                if mutation == "missing":
                    corrupted[field].pop(next(iter(corrupted[field])))
                else:
                    corrupted[field]["unfrozen_extra"] = ["unexpected"] if field == "commands" else "0" * 64
                with self.subTest(field=field, mutation=mutation), self.assertRaises(
                    runner.PreRunAuthorizationError
                ):
                    runner.validate_authorization_record(
                        corrupted,
                        gate,
                        manifest_sha256=manifest_sha,
                        sequence_sha256=sequence_sha,
                        quadrature_order=16,
                        current_input_sha256=current_hashes,
                    )

        for order in runner.ALLOWED_QUADRATURE_ORDERS:
            for filename in runner.REQUIRED_BUNDLE_FILES:
                corrupted = copy.deepcopy(authorization)
                del corrupted["bundle_file_sha256"][f"q{order}"][filename]
                with self.subTest(order=order, filename=filename), self.assertRaisesRegex(
                    runner.PreRunAuthorizationError, f"q{order} bundle must pin all six"
                ):
                    runner.validate_authorization_record(
                        corrupted,
                        gate,
                        manifest_sha256=manifest_sha,
                        sequence_sha256=sequence_sha,
                        quadrature_order=16,
                        current_input_sha256=current_hashes,
                    )

    def test_synthetic_campaign_environment_hashes_the_actual_binaries(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            binaries = {
                "gismo_campaign_mechanics_driver": root / "gismo-driver",
                "rust_h0_assembly_driver": root / "rust-assembly",
                "rust_cli": root / "rust-cli",
            }
            records = {}
            for name, path in binaries.items():
                contents = f"synthetic {name}".encode()
                path.write_bytes(contents)
                records[name] = {"path": str(path), "sha256": digest(contents)}
            wrapper_path = root / runner.CAMPAIGN_WRAPPER_RELATIVE
            wrapper_path.parent.mkdir(parents=True, exist_ok=True)
            wrapper_bytes = b"synthetic pinned campaign wrapper"
            wrapper_path.write_bytes(wrapper_bytes)
            payload = {
                "campaign_executables": records,
                "process_local_protocol_wrapper": {
                    "path": runner.CAMPAIGN_WRAPPER_RELATIVE.as_posix(),
                    "sha256": digest(wrapper_bytes),
                },
            }

            def save_payload() -> None:
                unsigned = dict(payload)
                unsigned.pop("manifest_sha256", None)
                canonical = json.dumps(
                    unsigned, sort_keys=True, separators=(",", ":"), ensure_ascii=True
                ).encode("ascii")
                payload["manifest_sha256"] = digest(canonical)
                environment_path.write_text(json.dumps(payload), encoding="utf-8")

            environment_path = root / runner.ENVIRONMENT_RELATIVE
            environment_path.parent.mkdir(parents=True)
            save_payload()
            actual, _ = runner._read_pinned_campaign_binaries(root)
            self.assertEqual(
                actual,
                {
                    "gismo_mechanics": records["gismo_campaign_mechanics_driver"]["sha256"],
                    "rust_h0_assembly": records["rust_h0_assembly_driver"]["sha256"],
                    "frozen_rust_cli": records["rust_cli"]["sha256"],
                },
            )
            binaries["gismo_campaign_mechanics_driver"].write_bytes(b"replaced")
            with self.assertRaisesRegex(runner.PreRunAuthorizationError, "absent or changed"):
                runner._read_pinned_campaign_binaries(root)

            binaries["gismo_campaign_mechanics_driver"].write_bytes(
                f"synthetic gismo_campaign_mechanics_driver".encode()
            )
            payload["process_local_protocol_wrapper"]["path"] = "scripts/other-wrapper.py"
            save_payload()
            with self.assertRaisesRegex(runner.PreRunAuthorizationError, "different process-local wrapper"):
                runner._read_pinned_campaign_binaries(root)

            payload["process_local_protocol_wrapper"]["path"] = (
                runner.CAMPAIGN_WRAPPER_RELATIVE.as_posix()
            )
            payload["process_local_protocol_wrapper"]["sha256"] = "0" * 64
            save_payload()
            with self.assertRaisesRegex(runner.PreRunAuthorizationError, "process-local wrapper is absent or changed"):
                runner._read_pinned_campaign_binaries(root)

    def test_disabled_tracked_gate_stops_before_solver_or_output(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            manifest_path, sequence_path, authorization_path, output_path = synthetic_git_repository(root)
            manifest_bytes = manifest_path.read_bytes()
            sequence_bytes = sequence_path.read_bytes()
            expected_manifest_sha = digest(manifest_bytes)
            expected_sequence_sha = digest(sequence_bytes)
            expected_index_sha = digest((root / runner.INDEX_RELATIVE).read_bytes())
            with (
                patch.object(runner, "ROOT", root),
                patch.object(runner, "MANIFEST_SHA256", expected_manifest_sha),
                patch.object(runner, "PILOT_SEQUENCE_SHA256", expected_sequence_sha),
                patch.object(runner, "MANIFEST_INDEX_SHA256", expected_index_sha),
                patch.object(runner, "_solve_authorized_h0", side_effect=AssertionError("solver called")) as solve,
                patch.object(
                    runner.structural_oracle,
                    "load_manifest",
                    side_effect=AssertionError("structural oracle called"),
                ) as load_manifest,
                self.assertRaisesRegex(runner.PreRunAuthorizationError, "gate is disabled"),
            ):
                runner.run_authorized_reference(
                    manifest_path=manifest_path,
                    sequence_path=sequence_path,
                    authorization_path=authorization_path,
                    quadrature_order=16,
                    output_path=output_path,
                )
            solve.assert_not_called()
            load_manifest.assert_not_called()
            self.assertFalse(output_path.exists())

    def test_dirty_gate_or_environment_stops_before_oracle_or_output(self) -> None:
        for label, relative in (
            ("pre_run_gate", runner.GATE_RELATIVE),
            ("campaign_environment", runner.ENVIRONMENT_RELATIVE),
            ("oracle_environment", runner.ORACLE_ENVIRONMENT_RELATIVE),
            ("authorization_record", runner.AUTHORIZATION_RELATIVE),
        ):
            with self.subTest(input=label), tempfile.TemporaryDirectory() as temporary:
                root = Path(temporary)
                manifest_path, sequence_path, authorization_path, output_path = (
                    synthetic_git_repository(root)
                )
                dirty_path = root / relative
                dirty_path.write_bytes(dirty_path.read_bytes() + b"\nchanged after freeze")
                expected_manifest_sha = digest(manifest_path.read_bytes())
                expected_sequence_sha = digest(sequence_path.read_bytes())
                expected_index_sha = digest((root / runner.INDEX_RELATIVE).read_bytes())
                with (
                    patch.object(runner, "ROOT", root),
                    patch.object(runner, "MANIFEST_SHA256", expected_manifest_sha),
                    patch.object(runner, "PILOT_SEQUENCE_SHA256", expected_sequence_sha),
                    patch.object(runner, "MANIFEST_INDEX_SHA256", expected_index_sha),
                    patch.object(
                        runner,
                        "_solve_authorized_h0",
                        side_effect=AssertionError("SciPy oracle called"),
                    ) as solve,
                    patch.object(
                        runner.structural_oracle,
                        "load_manifest",
                        side_effect=AssertionError("structural oracle called"),
                    ) as load_manifest,
                    self.assertRaisesRegex(
                        runner.PreRunAuthorizationError, f"dirty relative to HEAD: {label}"
                    ),
                ):
                    runner.run_authorized_reference(
                        manifest_path=manifest_path,
                        sequence_path=sequence_path,
                        authorization_path=authorization_path,
                        quadrature_order=16,
                        output_path=output_path,
                    )
                solve.assert_not_called()
                load_manifest.assert_not_called()
                self.assertFalse(output_path.exists())

    def test_mismatched_scipy_argv_stops_before_oracle_or_output(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            manifest_path, sequence_path, authorization_path, output_path = (
                synthetic_git_repository(root)
            )
            authorized_argv = ["runner.py", "--quadrature-order", "16", "--output", "approved.json"]
            authorize_synthetic_repository(root, authorized_argv)
            manifest_sha = digest(manifest_path.read_bytes())
            sequence_sha = digest(sequence_path.read_bytes())
            current_hashes = runner._current_input_hashes(root)
            invocation_argv = ["runner.py", "--quadrature-order", "16", "--output", "other.json"]
            with (
                patch.object(runner, "ROOT", root),
                patch.object(runner, "MANIFEST_SHA256", manifest_sha),
                patch.object(runner, "PILOT_SEQUENCE_SHA256", sequence_sha),
                patch.object(runner, "MANIFEST_INDEX_SHA256", current_hashes["manifest_index"]),
                patch.object(runner, "MAPPER_AUDIT_SHA256", current_hashes["gismo_mapper_audit"]),
                patch.object(runner, "BOUNDARY_AUDIT_SHA256", current_hashes["boundary_load_audit"]),
                patch.object(
                    runner,
                    "_solve_authorized_h0",
                    side_effect=AssertionError("SciPy oracle called"),
                ) as solve,
                patch.object(
                    runner.structural_oracle,
                    "load_manifest",
                    side_effect=AssertionError("structural oracle called"),
                ) as load_manifest,
                patch.object(
                    runner.reference,
                    "verify_environment",
                    side_effect=AssertionError("SciPy environment/oracle called"),
                ) as verify_environment,
                self.assertRaisesRegex(
                    runner.PreRunAuthorizationError,
                    "argv does not match the authorized scipy_q16",
                ),
            ):
                runner.run_authorized_reference(
                    manifest_path=manifest_path,
                    sequence_path=sequence_path,
                    authorization_path=authorization_path,
                    quadrature_order=16,
                    output_path=output_path,
                    invocation_argv=invocation_argv,
                )
            solve.assert_not_called()
            load_manifest.assert_not_called()
            verify_environment.assert_not_called()
            self.assertFalse(output_path.exists())

    def test_synthetic_result_records_exact_authorized_argv_and_auth_digest(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            manifest_path, sequence_path, authorization_path, output_path = (
                synthetic_git_repository(root)
            )
            authorized_argv = [
                "runner.py", "--manifest", str(manifest_path), "--sequence",
                str(sequence_path), "--authorization-record", str(authorization_path),
                "--quadrature-order", "16", "--output", str(output_path),
            ]
            authorize_synthetic_repository(root, authorized_argv)
            manifest_bytes = manifest_path.read_bytes()
            sequence_bytes = sequence_path.read_bytes()
            current_hashes = runner._current_input_hashes(root)
            current_binaries = {
                "gismo_mechanics": "1" * 64,
                "rust_h0_assembly": "2" * 64,
                "frozen_rust_cli": "3" * 64,
            }
            with (
                patch.object(runner, "ROOT", root),
                patch.object(runner, "MANIFEST_SHA256", digest(manifest_bytes)),
                patch.object(runner, "PILOT_SEQUENCE_SHA256", digest(sequence_bytes)),
                patch.object(runner, "MANIFEST_INDEX_SHA256", current_hashes["manifest_index"]),
                patch.object(runner, "MAPPER_AUDIT_SHA256", current_hashes["gismo_mapper_audit"]),
                patch.object(runner, "BOUNDARY_AUDIT_SHA256", current_hashes["boundary_load_audit"]),
                patch.object(runner, "_read_pinned_campaign_binaries", return_value=(current_binaries, {})),
                patch.object(runner, "_verify_oracle_environment"),
                patch.object(runner.reference, "verify_environment", return_value={}),
                patch.object(
                    runner.structural_oracle,
                    "load_manifest",
                    return_value=json.loads(manifest_bytes),
                ),
                patch.object(
                    runner,
                    "_solve_authorized_h0",
                    return_value={
                        "schema": "fieldcraft_scipy_h0_reference_v1",
                        "case": "x64_y64",
                        "level": 0,
                        "quadrature_order": 16,
                        "mechanics_solved": True,
                    },
                ) as solve,
            ):
                receipt = runner.run_authorized_reference(
                    manifest_path=manifest_path,
                    sequence_path=sequence_path,
                    authorization_path=authorization_path,
                    quadrature_order=16,
                    output_path=output_path,
                    invocation_argv=authorized_argv,
                )

            self.assertEqual(receipt["command_argv"], authorized_argv)
            self.assertEqual(receipt["authorization_record_sha256"], digest(authorization_path.read_bytes()))
            written = json.loads(output_path.read_bytes())
            self.assertEqual(written["command_argv"], authorized_argv)
            self.assertEqual(
                written["authorization_record_sha256"],
                digest(authorization_path.read_bytes()),
            )
            solve.assert_called_once()

    def test_tampered_gismo_bundle_stops_before_scipy_assembly_or_output(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            manifest_path, sequence_path, authorization_path, output_path = (
                synthetic_git_repository(root)
            )
            authorized_argv = ["runner.py", "--quadrature-order", "16", "--output", "approved.json"]
            authorize_synthetic_repository(root, authorized_argv)
            authorization = json.loads(authorization_path.read_bytes())
            verified = runner._verify_authorized_bundle_directories(root, authorization)
            self.assertEqual(set(verified), {"q16", "q32"})
            bundle_directory = Path(verified["q32"])
            (bundle_directory / "geometry.xml").write_bytes(b"changed after authorization")
            manifest_sha = digest(manifest_path.read_bytes())
            sequence_sha = digest(sequence_path.read_bytes())
            current_hashes = runner._current_input_hashes(root)
            with (
                patch.object(runner, "ROOT", root),
                patch.object(runner, "MANIFEST_SHA256", manifest_sha),
                patch.object(runner, "PILOT_SEQUENCE_SHA256", sequence_sha),
                patch.object(runner, "MANIFEST_INDEX_SHA256", current_hashes["manifest_index"]),
                patch.object(runner, "MAPPER_AUDIT_SHA256", current_hashes["gismo_mapper_audit"]),
                patch.object(runner, "BOUNDARY_AUDIT_SHA256", current_hashes["boundary_load_audit"]),
                patch.object(
                    runner,
                    "_solve_authorized_h0",
                    side_effect=AssertionError("SciPy oracle called"),
                ) as solve,
                patch.object(
                    runner.structural_oracle,
                    "load_manifest",
                    side_effect=AssertionError("structural oracle called"),
                ) as load_manifest,
                patch.object(
                    runner.reference,
                    "verify_environment",
                    side_effect=AssertionError("SciPy environment/oracle called"),
                ) as verify_environment,
                self.assertRaisesRegex(
                    runner.PreRunAuthorizationError,
                    "q32 bundle file hash mismatch: geometry.xml",
                ),
            ):
                runner.run_authorized_reference(
                    manifest_path=manifest_path,
                    sequence_path=sequence_path,
                    authorization_path=authorization_path,
                    quadrature_order=16,
                    output_path=output_path,
                    invocation_argv=authorized_argv,
                )
            solve.assert_not_called()
            load_manifest.assert_not_called()
            verify_environment.assert_not_called()
            self.assertFalse(output_path.exists())

    def test_q32_analysis_map_must_name_q32(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            _manifest, _sequence, authorization_path, _output = synthetic_git_repository(root)
            authorize_synthetic_repository(
                root, ["runner.py", "--quadrature-order", "16", "--output", "approved.json"]
            )
            authorization = json.loads(authorization_path.read_bytes())
            q32_directory = Path(authorization["commands"]["gismo_q32"][-1])
            analysis_path = q32_directory / "analysis-map.json"
            analysis = json.loads(analysis_path.read_bytes())
            analysis["quadrature_request"]["qB"] = 16
            analysis["quadrature_request"]["requested_order"] = 16
            analysis_bytes = json.dumps(
                analysis, sort_keys=True, separators=(",", ":")
            ).encode()
            analysis_path.write_bytes(analysis_bytes)
            authorization["bundle_file_sha256"]["q32"]["analysis-map.json"] = digest(
                analysis_bytes
            )
            with self.assertRaisesRegex(
                runner.PreRunAuthorizationError, "q32 analysis map does not match"
            ):
                runner._verify_authorized_bundle_directories(root, authorization)


if __name__ == "__main__":
    unittest.main()
