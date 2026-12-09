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
    return subprocess.run(
        [str(binary), "--bundle", str(bundle), "--quadrature-order", str(order),
         "--output", str(output), "--validate-only"],
        check=False, capture_output=True, text=True,
    )


def run_frozen_pilot(binary: pathlib.Path, bundle: pathlib.Path, output: pathlib.Path,
                     sequence_sha: str):
    return subprocess.run(
        [str(binary), "--bundle", str(bundle), "--quadrature-order", "16",
         "--output", str(output), "--run-frozen-pilot", sequence_sha],
        check=False, capture_output=True, text=True,
    )


def check_command_contract(repository: pathlib.Path):
    source = (repository / "tools/gismo/fieldcraft_pilot_authorization.cpp").read_text()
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
    print("FieldCraft validate-only q16/q32 and blocked-pilot checks passed; no solver path invoked")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
