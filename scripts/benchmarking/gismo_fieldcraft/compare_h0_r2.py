#!/usr/bin/env python3
"""Compare the fixed FieldCraft x64_y64 h0 q16/q32 Rust and G+Smo runs."""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
SCRIPT_DIR = Path(__file__).resolve().parent
REQUIRED_INPUT_KEYS = {
    "source_model", "mechanical_job", "h0_manifest", "manifest_index",
    "boundary_audit", "mapper_audit",
}
REQUIRED_BUNDLE_FILES = {
    "geometry.xml", "geometry-map.json", "analysis-map.json",
    "boundary-map.json", "source-manifest.json", "export-audit.json",
}
FROZEN_INPUT_REVISION = "8f9639ebc8ab888918dc3722b052476c25911287"
PARENT_PROTOCOL_COMMIT = "17cb84e39a15d44f8fa58e248790ad2de18fdeba"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
import compare_h0_pilot as base  # noqa: E402


class R2ComparisonError(RuntimeError):
    """The output set does not satisfy the fixed r2 comparison contract."""


def _arguments(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=base.DEFAULT_MANIFEST)
    parser.add_argument("--index", type=Path, default=base.DEFAULT_INDEX)
    parser.add_argument("--boundary-load-audit", type=Path, default=base.BOUNDARY_LOAD_AUDIT)
    parser.add_argument("--r2-input-manifest", type=Path, required=True)
    parser.add_argument("--input-manifest-sha256", required=True)
    parser.add_argument("--protocol-sha256", required=True)
    for role in ("scipy", "rust-assembly", "rust-solve", "gismo"):
        for order in base.EXPECTED_QUADRATURES:
            parser.add_argument(f"--{role}-q{order}", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args(argv)


def _add_gate(report: dict[str, Any], name: str, value: float, limit: float) -> None:
    base._gate(report, name, value, limit)


def compare(args: argparse.Namespace) -> dict[str, Any]:
    if not re.fullmatch(r"[0-9a-f]{64}", args.protocol_sha256):
        raise R2ComparisonError("protocol digest must be a SHA-256 value")
    if base.sha256(args.r2_input_manifest) != args.input_manifest_sha256:
        raise R2ComparisonError("r2 input-manifest digest differs from the frozen protocol")
    r2_inputs = base._read_json(args.r2_input_manifest, "r2 input manifest")
    if r2_inputs.get("schema") != "fieldcraft_h0_r2_inputs_v1":
        raise R2ComparisonError("unsupported r2 input-manifest schema")
    inputs = r2_inputs.get("inputs")
    binaries = r2_inputs.get("binaries")
    bundles = r2_inputs.get("bundles")
    scipy_references = r2_inputs.get("scipy_references")
    if not isinstance(inputs, dict) or set(inputs) != REQUIRED_INPUT_KEYS:
        raise R2ComparisonError("r2 manifest does not pin the complete input set")
    if not isinstance(binaries, dict) or set(binaries) != {"rust_cli", "rust_kf", "gismo"}:
        raise R2ComparisonError("r2 manifest does not pin the three solver binaries")
    if not isinstance(bundles, dict) or set(bundles) != {"q16", "q32"}:
        raise R2ComparisonError("r2 manifest does not pin both q16/q32 G+Smo bundles")
    if not isinstance(scipy_references, dict) or set(scipy_references) != {"q16", "q32"}:
        raise R2ComparisonError("r2 manifest does not pin both SciPy oracle results")
    for key, entry in inputs.items():
        path = Path(entry.get("path", ""))
        if not path.is_absolute():
            path = ROOT / path
        if not path.is_file() or base.sha256(path) != entry.get("sha256"):
            raise R2ComparisonError(f"pinned input changed after the mechanics run: {key}")
    for key, entry in binaries.items():
        path = Path(entry.get("path", ""))
        if not path.is_absolute():
            path = ROOT / path
        if not path.is_file() or base.sha256(path) != entry.get("sha256"):
            raise R2ComparisonError(f"pinned executable changed after the mechanics run: {key}")
    for order in base.EXPECTED_QUADRATURES:
        label = f"q{order}"
        bundle = bundles[label]
        bundle_dir = Path(bundle.get("directory", ""))
        if not bundle_dir.is_absolute():
            bundle_dir = ROOT / bundle_dir
        files = bundle.get("files")
        if not isinstance(files, dict) or set(files) != REQUIRED_BUNDLE_FILES:
            raise R2ComparisonError(f"{label} bundle manifest is incomplete")
        for name, digest in files.items():
            path = bundle_dir / name
            if not path.is_file() or base.sha256(path) != digest:
                raise R2ComparisonError(f"{label} geometry bundle changed after the solve: {name}")
        reference = scipy_references[label]
        reference_path = Path(reference.get("path", ""))
        if not reference_path.is_absolute():
            reference_path = ROOT / reference_path
        if not reference_path.is_file() or base.sha256(reference_path) != reference.get("sha256"):
            raise R2ComparisonError(f"pinned SciPy {label} oracle changed after preflight")
    manifest = base._validate_manifest(args.manifest, args.index)
    manifest_sha = base.sha256(args.manifest)
    records: dict[str, dict[int, dict[str, Any]]] = {}
    paths: dict[str, dict[int, Path]] = {}
    roles = (("scipy", "scipy"), ("rust-assembly", "rust_assembly"),
             ("rust-solve", "rust_solve"), ("gismo", "gismo"))
    for option, engine in roles:
        records[engine], paths[engine] = {}, {}
        for order in base.EXPECTED_QUADRATURES:
            path = getattr(args, f"{option.replace('-', '_')}_q{order}")
            if engine == "scipy":
                expected_reference = Path(scipy_references[f"q{order}"]["path"])
                if not expected_reference.is_absolute():
                    expected_reference = ROOT / expected_reference
                if path.resolve() != expected_reference.resolve():
                    raise R2ComparisonError(f"SciPy q{order} input path differs from the pinned oracle")
            records[engine][order] = base._read_json(path, f"{engine} q{order}")
            paths[engine][order] = path

    boundary = base._read_json(args.boundary_load_audit, "boundary-load audit")
    report = base.compare_pilot(manifest, manifest_sha, records, boundary_audit=boundary)
    report["schema"] = "fieldcraft_h0_r2_comparison_v1"
    report["protocol_sha256"] = args.protocol_sha256
    report["r2_input_manifest_sha256"] = args.input_manifest_sha256
    report["pinned_binaries"] = binaries
    report["pinned_bundles"] = bundles

    for order in base.EXPECTED_QUADRATURES:
        assembly_record = records["rust_assembly"][order]
        gismo_record = records["gismo"][order]
        expected_model_sha = manifest["source"]["model_sha256"]
        if (
            assembly_record.get("execution_protocol") != "fieldcraft_h0_r2"
            or assembly_record.get("frozen_input_revision") != FROZEN_INPUT_REVISION
            or assembly_record.get("parent_protocol_commit") != PARENT_PROTOCOL_COMMIT
            or assembly_record.get("source_model_sha256") != expected_model_sha
            or gismo_record.get("pilot_protocol") != "fieldcraft_h0_r2"
        ):
            raise R2ComparisonError(f"q{order} solver output does not identify the committed r2 run")
        expected_assembly_sha = binaries["rust_kf"]["sha256"]
        if assembly_record.get("assembly_binary_sha256") != expected_assembly_sha:
            raise R2ComparisonError(f"q{order} Rust K/F output came from a different executable")
        expected_bundle_files = bundles[f"q{order}"]["files"]
        if set(expected_bundle_files) != REQUIRED_BUNDLE_FILES:
            raise R2ComparisonError(f"q{order} bundle manifest does not pin the required files")
        expected_gismo_hashes = {
            name.replace(".", "_"): digest for name, digest in expected_bundle_files.items()
        }
        if gismo_record.get("input_hashes") != expected_gismo_hashes:
            raise R2ComparisonError(f"q{order} G+Smo output used a different geometry/boundary bundle")
        if gismo_record.get("binary_sha256") != binaries["gismo"]["sha256"]:
            raise R2ComparisonError(f"q{order} G+Smo output came from a different executable")
        scipy = base._make_run("scipy", order, records["scipy"][order], manifest, manifest_sha)
        rust = base._make_run("rust_assembly", order, records["rust_assembly"][order], manifest, manifest_sha)
        gismo = base._make_run("gismo", order, records["gismo"][order], manifest, manifest_sha)
        label = f"q{order}"
        for engine, candidate in (("rust", rust), ("gismo", gismo)):
            _add_gate(
                report,
                f"{engine}_{label}_stiffness_vs_scipy",
                base._relative(candidate.matrix, scipy.matrix, norm="frobenius"),
                base.THRESHOLDS["stiffness_relative_frobenius"],
            )
            _add_gate(
                report,
                f"{engine}_{label}_force_vs_scipy",
                base._vector_relative(candidate.force, scipy.force),
                base.THRESHOLDS["force_relative_l2"],
            )
        _add_gate(
            report,
            f"rust_gismo_{label}_stiffness_cross_defect",
            base._relative(rust.matrix, gismo.matrix, norm="frobenius"),
            base.THRESHOLDS["stiffness_relative_frobenius"],
        )
        _add_gate(
            report,
            f"rust_gismo_{label}_force_cross_defect",
            base._vector_relative(rust.force, gismo.force),
            base.THRESHOLDS["force_relative_l2"],
        )
        rust_solution = base._make_run(
            "rust_solve", order, records["rust_solve"][order], manifest, manifest_sha,
            matrix=rust.matrix, force=rust.force,
        )
        for engine, candidate in (("rust", rust_solution), ("gismo", gismo)):
            _add_gate(
                report,
                f"{engine}_{label}_displacement_coefficients_vs_scipy",
                base._vector_relative(candidate.displacement, scipy.displacement),
                base.THRESHOLDS["displacement_coefficient_relative_l2"],
            )
            physical = base._physical_l2_error(
                manifest, candidate.displacement, scipy.displacement, order=32
            )
            _add_gate(
                report,
                f"{engine}_{label}_displacement_physical_l2_vs_scipy",
                physical,
                base.THRESHOLDS["displacement_physical_l2_relative"],
            )
        _add_gate(
            report,
            f"rust_gismo_{label}_displacement_coefficients",
            base._vector_relative(rust_solution.displacement, gismo.displacement),
            base.THRESHOLDS["displacement_coefficient_relative_l2"],
        )

    report["r2_input_sha256"] = {
        "manifest": manifest_sha,
        "manifest_index": base.sha256(args.index),
        "boundary_load_audit": base.sha256(args.boundary_load_audit),
        "input_manifest": base.sha256(args.r2_input_manifest),
        **{
            f"{engine}_q{order}": base.sha256(path)
            for engine, outputs in paths.items()
            for order, path in outputs.items()
        },
    }
    report["status"] = "passed" if not report["failures"] else "failed"
    return report


def _write_once(path: Path, report: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = (json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()
    descriptor = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    with os.fdopen(descriptor, "wb") as stream:
        stream.write(payload)
        stream.flush()
        os.fsync(stream.fileno())


def main(argv: list[str] | None = None) -> int:
    args = _arguments(argv)
    try:
        report = compare(args)
    except (OSError, KeyError, TypeError, ValueError, base.ComparisonError, R2ComparisonError) as error:
        report = {
            "schema": "fieldcraft_h0_r2_comparison_v1",
            "status": "refused",
            "protocol_sha256": args.protocol_sha256,
            "r2_input_manifest_sha256": args.input_manifest_sha256,
            "gates": {},
            "failures": [str(error)],
        }
    _write_once(args.output, report)
    print(json.dumps({
        "status": report["status"],
        "output": str(args.output),
        "failed_gates": len(report.get("failures", [])),
    }, sort_keys=True))
    return 0 if report["status"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
