"""Synthetic authorization tests; none assembles or solves FieldCraft."""

from __future__ import annotations

import copy
import hashlib
import json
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


def synthetic_manifest() -> bytes:
    return json.dumps(
        {
            "schema": "fieldcraft_rational_q2_c0_manifest_v1",
            "case": "x64_y64",
            "frozen_protocol_commit": runner.PROTOCOL_COMMIT,
            "frozen_input_revision": runner.INPUT_REVISION,
            "space": {"level": 0},
        },
        sort_keys=True,
        separators=(",", ":"),
    ).encode()


def authorization_fixture(manifest_sha: str, sequence_sha: str, env_sha: str, oracle_env_sha: str):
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
        "input_sha256": {
            "manifest": manifest_sha,
            "pilot_sequence": sequence_sha,
            "manifest_index": runner.MANIFEST_INDEX_SHA256,
            "gismo_mapper_audit": runner.MAPPER_AUDIT_SHA256,
            "boundary_load_audit": runner.BOUNDARY_AUDIT_SHA256,
            "campaign_environment": env_sha,
            "oracle_environment": oracle_env_sha,
        },
        "binary_sha256": binaries,
        "bundle_file_sha256": bundles,
        "evidence": {key: True for key in runner.REQUIRED_EVIDENCE},
        "commands": {key: f"synthetic command {key}" for key in runner.REQUIRED_COMMANDS},
    }
    gate = {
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
    return authorization, gate


class ScipyH0RunnerAuthorizationTests(unittest.TestCase):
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
        current_hashes = {"campaign_environment": "c" * 64, "oracle_environment": "d" * 64}
        authorization, gate = authorization_fixture(
            manifest_sha, sequence_sha, current_hashes["campaign_environment"], current_hashes["oracle_environment"]
        )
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
        current_hashes = {"campaign_environment": "c" * 64, "oracle_environment": "d" * 64}
        authorization, gate = authorization_fixture(
            manifest_sha, sequence_sha, current_hashes["campaign_environment"], current_hashes["oracle_environment"]
        )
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

    def test_synthetic_gate_refuses_changed_sequence_manifest_or_campaign_hash(self) -> None:
        manifest_sha = "a" * 64
        sequence_sha = "b" * 64
        current_hashes = {"campaign_environment": "c" * 64, "oracle_environment": "d" * 64}
        authorization, gate = authorization_fixture(
            manifest_sha, sequence_sha, current_hashes["campaign_environment"], current_hashes["oracle_environment"]
        )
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
                current_input_sha256={"campaign_environment": "f" * 64, "oracle_environment": "d" * 64},
                current_binary_sha256={
                    "gismo_mechanics": "1" * 64,
                    "rust_h0_assembly": "2" * 64,
                    "frozen_rust_cli": "3" * 64,
                },
            )

    def test_synthetic_authorization_refuses_replaced_binary(self) -> None:
        manifest_sha = "a" * 64
        sequence_sha = "b" * 64
        current_hashes = {"campaign_environment": "c" * 64, "oracle_environment": "d" * 64}
        authorization, gate = authorization_fixture(
            manifest_sha, sequence_sha, current_hashes["campaign_environment"], current_hashes["oracle_environment"]
        )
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
            payload = {"campaign_executables": records}
            canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
            payload["manifest_sha256"] = digest(canonical)
            environment_path = root / runner.ENVIRONMENT_RELATIVE
            environment_path.parent.mkdir(parents=True)
            environment_path.write_text(json.dumps(payload), encoding="utf-8")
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

    def test_disabled_tracked_gate_stops_before_solver_or_output(self) -> None:
        manifest_bytes = synthetic_manifest()
        sequence_bytes = b"synthetic frozen q16/q32 procedure\n"
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            manifest_path = root / runner.MANIFEST_RELATIVE
            sequence_path = root / runner.SEQUENCE_RELATIVE
            manifest_path.parent.mkdir(parents=True)
            sequence_path.parent.mkdir(parents=True)
            manifest_path.write_bytes(manifest_bytes)
            sequence_path.write_bytes(sequence_bytes)
            (root / runner.INDEX_RELATIVE).parent.mkdir(parents=True, exist_ok=True)
            (root / runner.INDEX_RELATIVE).write_bytes(b"synthetic index")
            environment_path = root / runner.ENVIRONMENT_RELATIVE
            environment_path.parent.mkdir(parents=True, exist_ok=True)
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
            gate_path = root / runner.GATE_RELATIVE
            gate_path.parent.mkdir(parents=True, exist_ok=True)
            gate_path.write_text(json.dumps(gate), encoding="utf-8")
            authorization_path = root / "authorization.json"
            authorization_path.write_text("{}", encoding="utf-8")
            output_path = root / "results/q16.json"
            expected_manifest_sha = digest(manifest_bytes)
            expected_sequence_sha = digest(sequence_bytes)
            expected_index_sha = digest((root / runner.INDEX_RELATIVE).read_bytes())
            with (
                patch.object(runner, "ROOT", root),
                patch.object(runner, "MANIFEST_SHA256", expected_manifest_sha),
                patch.object(runner, "PILOT_SEQUENCE_SHA256", expected_sequence_sha),
                patch.object(runner, "MANIFEST_INDEX_SHA256", expected_index_sha),
                patch.object(runner, "_solve_authorized_h0", side_effect=AssertionError("solver called")) as solve,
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
            self.assertFalse(output_path.exists())


if __name__ == "__main__":
    unittest.main()
