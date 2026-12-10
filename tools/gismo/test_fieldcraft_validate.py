#!/usr/bin/env python3
"""Exercise only the solve-free FieldCraft bundle validation path."""

import hashlib
import json
import pathlib
import re
import subprocess
import sys
import tempfile


def run(binary: pathlib.Path, bundle: pathlib.Path, order: int, output: pathlib.Path):
    argv = [
        str(binary), "--bundle", str(bundle), "--quadrature-order", str(order),
        "--output", str(output), "--validate-only",
    ]
    return subprocess.run(
        argv,
        check=False, capture_output=True, text=True,
    )


def run_frozen_pilot(binary: pathlib.Path, bundle: pathlib.Path, output: pathlib.Path,
                     sequence_sha: str):
    return subprocess.run(
        [str(binary), "--bundle", str(bundle), "--quadrature-order", "16",
         "--output", str(output), "--run-frozen-pilot", sequence_sha],
        check=False, capture_output=True, text=True,
    )


def run_r2(binary: pathlib.Path, bundle: pathlib.Path, order: int, output: pathlib.Path):
    return subprocess.run(
        [str(binary), "--bundle", str(bundle), "--quadrature-order", str(order),
         "--output", str(output), "--run-r2"],
        check=False, capture_output=True, text=True,
    )


def check_command_contract(repository: pathlib.Path):
    source = (repository / "tools/gismo/fieldcraft_pilot_authorization.cpp").read_text()
    driver = (repository / "tools/gismo/fieldcraft_elasticity.cpp").read_text()
    declaration = re.search(r"kCommandKeys\s*=\s*\{\{(.*?)\}\};", source, re.S)
    assert declaration, "C++ authorization command-key declaration is missing"
    actual = re.findall(r'"([^\"]+)"', declaration.group(1))
    expected = {
        "scipy_q16", "scipy_q32", "rust_q16", "rust_q32", "gismo_q16", "gismo_q32",
        "rust_assembly_q16", "rust_assembly_q32",
    }
    assert len(actual) == 8 and set(actual) == expected, actual
    assert 'args.quadrature_order == 16 ? "gismo_q16" : "gismo_q32"' in source
    assert "if (result.at(runKey) != args.argv)" in source
    assert "std::string requireFrozenPilotGate" in source
    assert "return sha256(authorizationBytes);" in source
    assert "environmentSha != pins.get<std::string>(\"campaign_environment\")" in source
    assert 'record.get<std::string>("file_sha256", "") != environmentSha' in source
    assert 'record.get<std::string>("embedded_manifest_sha256", "") != embeddedSha' in source
    assert 'if (!readiness.get_child("blockers").empty())' in source
    assert "args.authorization_record_sha256 = fieldcraft::requireFrozenPilotGate(args, binaryPath)" in driver
    assert 'if (args.mode == "run-frozen-pilot")' in driver
    assert 'if (args.mode == "run-r2") out["pilot_protocol"] = "fieldcraft_h0_r2";' in driver
    assert 'if (args.mode == "run-r2")\n                std::cout << "running FieldCraft h0 mechanics under protocol r2; q"' in driver
    assert 'out["command_argv"] = JsonOut(::Json::arrayValue)' in driver
    assert 'out["command_argv"].append(argument)' in driver
    assert 'out["authorization_record_sha256"]' in driver
    assert 'out["pilot_sequence_sha256"]' in driver
    assert 'if (bundleSeen) throw std::runtime_error("repeated --bundle option")' in driver
    assert 'if (quadratureSeen) throw std::runtime_error("repeated --quadrature-order option")' in driver
    assert "::link(temporaryPath.data(), filename.c_str())" in driver
    pin_reader = source.split("readCommandPins(", 1)[1].split("\n}\n", 1)[0]
    assert "rust_assembly_" not in pin_reader
    assert 'commands.at("gismo_q16")' in source and 'commands.at("gismo_q32")' in source


def main() -> int:
    if len(sys.argv) != 4:
        raise SystemExit("usage: test_fieldcraft_validate.py EXECUTABLE Q16_BUNDLE Q32_BUNDLE")
    binary, q16, q32 = map(lambda value: pathlib.Path(value).resolve(), sys.argv[1:])
    repository = pathlib.Path(__file__).resolve().parents[2]
    check_command_contract(repository)
    with tempfile.TemporaryDirectory(prefix="fieldcraft-validate-") as temporary:
        root = pathlib.Path(temporary)
        for order, bundle in ((16, q16), (32, q32)):
            output = root / f"q{order}.json"
            result = run(binary, bundle, order, output)
            assert result.returncode == 0, result.stderr
            data = json.loads(output.read_text())
            assert data["schema"] == "gismo_fieldcraft_bundle_validation_v1"
            assert data["status"] == "input_validated_no_mechanics"
            assert data["mechanics_assembled_or_solved"] is False
            assert data["solver_invoked"] is False
            assert data["command_argv"] == [
                str(binary), "--bundle", str(bundle), "--quadrature-order", str(order),
                "--output", str(output), "--validate-only",
            ]
            assert data["output_path"] == str(output)
            assert data["authorization_record_sha256"] is None
            assert data["pilot_sequence_sha256"] is None
            assert data["quadrature_options"] == {"quA": 0, "quB": order}
            assert data["geometry"] == {
                "patch_count": 10, "interface_count": 11, "external_side_count": 38,
            }
            assert data["analysis_space"]["scalar_dofs"] == 171
            assert data["analysis_space"]["vector_dofs"] == 513
            assert data["mapping"]["canonical_c0_trace_pairs_checked"] == 99
            assert data["mapping"]["actual_gismo_mapper_verified"] is True
            assert data["mapping"]["gismo_trace_pairs_equal_for_xyz"] == 297
            assert data["boundary"]["support"]["face_count"] == 5
            assert data["boundary"]["load"]["face_count"] == 1
            assert data["boundary"]["support"]["identities_verified"] is True
            assert data["boundary"]["load"]["identities_verified"] is True
        mismatch_output = root / "q-mismatch.json"
        mismatch = run(binary, q16, 32, mismatch_output)
        assert mismatch.returncode != 0
        assert not mismatch_output.exists()
        r2_bad_order_output = root / "r2-bad-order.json"
        r2_bad_order = run_r2(binary, q16, 8, r2_bad_order_output)
        assert r2_bad_order.returncode != 0
        assert "quadrature order must be exactly 16 or 32" in r2_bad_order.stderr
        assert not r2_bad_order_output.exists()
        sequence = (repository / "docs/results/rust-gismo-fieldcraft-h0-pilot-sequence.md").read_bytes()
        sequence_sha = hashlib.sha256(sequence).hexdigest()
        blocked_output = root / "blocked-pilot.json"
        blocked = run_frozen_pilot(binary, q16, blocked_output, sequence_sha)
        assert blocked.returncode != 0
        assert not blocked_output.exists()
        authorization = repository / "tests/references/gismo_elasticity/fieldcraft_h0_pilot_authorization.json"
        if not authorization.exists():
            assert "fieldcraft_h0_pilot_authorization.json" in blocked.stderr, blocked.stderr
        else:
            assert any(token in blocked.stderr for token in (
                "authorization", "frozen pre-run gate keeps this FieldCraft pilot disabled",
                "campaign environment/executables are not fully pinned and refreshed",
                "actual fieldcraft_elasticity argv differs from committed command vector",
            )), blocked.stderr
        assert "geometry.xml" not in blocked.stderr, blocked.stderr
        preserved_output = root / "preserved-output.json"
        preserved_output.write_text("sentinel\n", encoding="utf-8")
        overwrite = run(binary, q16, 16, preserved_output)
        assert overwrite.returncode != 0
        assert preserved_output.read_text(encoding="utf-8") == "sentinel\n"

        duplicate_bundle_output = root / "duplicate-bundle.json"
        duplicate_bundle = subprocess.run(
            [str(binary), "--bundle", str(q16), "--bundle", str(q16),
             "--quadrature-order", "16", "--output", str(duplicate_bundle_output),
             "--validate-only"],
            check=False, capture_output=True, text=True,
        )
        assert duplicate_bundle.returncode != 0
        assert "repeated --bundle" in duplicate_bundle.stderr
        assert not duplicate_bundle_output.exists()

        duplicate_order_output = root / "duplicate-order.json"
        duplicate_order = subprocess.run(
            [str(binary), "--bundle", str(q16), "--quadrature-order", "16",
             "--quadrature-order", "16", "--output", str(duplicate_order_output),
             "--validate-only"],
            check=False, capture_output=True, text=True,
        )
        assert duplicate_order.returncode != 0
        assert "repeated --quadrature-order" in duplicate_order.stderr
        assert not duplicate_order_output.exists()

        malformed_order_output = root / "malformed-order.json"
        malformed_order = subprocess.run(
            [str(binary), "--bundle", str(q16), "--quadrature-order", "16junk",
             "--output", str(malformed_order_output), "--validate-only"],
            check=False, capture_output=True, text=True,
        )
        assert malformed_order.returncode != 0
        assert "exactly 16 or 32" in malformed_order.stderr
        assert not malformed_order_output.exists()

        missing_order_output = root / "missing-order.json"
        missing_order = subprocess.run(
            [str(binary), "--bundle", str(q16), "--output", str(missing_order_output),
             "--validate-only"],
            check=False, capture_output=True, text=True,
        )
        assert missing_order.returncode != 0
        assert not missing_order_output.exists()
    print("FieldCraft validate-only q16/q32 and blocked-pilot checks passed; no solver path invoked")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
