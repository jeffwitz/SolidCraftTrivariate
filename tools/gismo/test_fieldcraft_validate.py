#!/usr/bin/env python3
"""Exercise only the solve-free FieldCraft bundle validation path."""

import json
import pathlib
import subprocess
import sys
import tempfile


def run(binary: pathlib.Path, bundle: pathlib.Path, order: int, output: pathlib.Path):
    return subprocess.run(
        [str(binary), "--bundle", str(bundle), "--quadrature-order", str(order),
         "--output", str(output), "--validate-only"],
        check=False, capture_output=True, text=True,
    )


def main() -> int:
    if len(sys.argv) != 4:
        raise SystemExit("usage: test_fieldcraft_validate.py EXECUTABLE Q16_BUNDLE Q32_BUNDLE")
    binary, q16, q32 = map(lambda value: pathlib.Path(value).resolve(), sys.argv[1:])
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
    print("FieldCraft validate-only q16/q32 and mismatch checks passed; no solver path invoked")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
