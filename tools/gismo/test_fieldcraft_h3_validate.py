#!/usr/bin/env python3
"""Read back one pinned h3 bundle without invoking either mechanics path."""

import json
import pathlib
import subprocess
import sys
import tempfile


def main() -> int:
    if len(sys.argv) != 3:
        raise SystemExit("usage: test_fieldcraft_h3_validate.py EXECUTABLE H3_BUNDLE")
    binary, bundle = (pathlib.Path(value).resolve() for value in sys.argv[1:])
    if not binary.is_file() or not bundle.is_dir():
        raise SystemExit("the h3 executable and validated bundle directory must exist")
    with tempfile.TemporaryDirectory(prefix="fieldcraft-h3-validate-") as temporary:
        output = pathlib.Path(temporary) / "validation.json"
        argv = [
            str(binary), "--bundle", str(bundle), "--quadrature-order", "16",
            "--output", str(output), "--validate-only",
        ]
        result = subprocess.run(argv, check=False, capture_output=True, text=True)
        if result.returncode != 0:
            raise AssertionError(f"G+Smo h3 readback failed: {result.stderr}")
        record = json.loads(output.read_text(encoding="utf-8"))
        assert record["schema"] == "gismo_fieldcraft_bundle_validation_v1"
        assert record["status"] == "input_validated_no_mechanics"
        assert record["level"] == 3
        assert record["mechanics_assembled_or_solved"] is False
        assert record["solver_invoked"] is False
        assert record["command_argv"] == argv
        assert record["output_path"] == str(output)
        assert record["quadrature_options"] == {"quA": 0, "quB": 16}
        assert record["geometry"] == {
            "patch_count": 5120,
            "interface_count": 14144,
            "external_side_count": 2432,
        }
        assert record["analysis_space"] == {
            "degree": "Q2 x Q2 x Q2",
            "continuity": "C0",
            "scalar_dofs": 45951,
            "vector_dofs": 137853,
        }
        assert record["mapping"]["canonical_c0_trace_pairs_checked"] == 127296
        assert record["mapping"]["actual_gismo_mapper_verified"] is True
        assert record["mapping"]["gismo_trace_pairs_equal_for_xyz"] == 381888
        assert record["boundary"]["support"]["face_count"] == 320
        assert record["boundary"]["load"]["face_count"] == 64
        assert record["boundary"]["support"]["identities_verified"] is True
        assert record["boundary"]["load"]["identities_verified"] is True
    print("FieldCraft h3 XML, mapper, and boundary readback passed; no solver path invoked")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
