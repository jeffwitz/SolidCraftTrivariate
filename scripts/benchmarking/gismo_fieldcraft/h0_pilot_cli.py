"""Command-line loading and report writing for the frozen h0 comparator."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from h0_pilot_provenance import ProvenanceError, validate_provenance


ROLES = (
    ("scipy", "scipy"), ("rust-assembly", "rust_assembly"),
    ("rust-solve", "rust_solve"), ("gismo", "gismo"),
)


def _build_parser(api: Any) -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=api.__doc__)
    for option, default in (
        ("manifest", api.DEFAULT_MANIFEST), ("index", api.DEFAULT_INDEX),
        ("authorization-record", api.DEFAULT_AUTHORIZATION), ("pre-run-gate", api.DEFAULT_GATE),
        ("campaign-environment", api.DEFAULT_ENVIRONMENT), ("pilot-sequence", api.DEFAULT_SEQUENCE),
        ("boundary-load-audit", api.BOUNDARY_LOAD_AUDIT),
    ):
        parser.add_argument(f"--{option}", type=Path, default=default)
    for role, _ in ROLES:
        for order in api.EXPECTED_QUADRATURES:
            parser.add_argument(f"--{role}-q{order}", type=Path, required=True)
    for order in api.EXPECTED_QUADRATURES:
        parser.add_argument(f"--rust-receipt-q{order}", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    return parser


def _load_outputs(args: argparse.Namespace, api: Any) -> tuple[dict, dict, dict[str, str]]:
    records: dict[str, dict[int, dict[str, Any]]] = {}
    paths: dict[str, dict[int, Path]] = {}
    hashes = {"manifest": api.sha256(args.manifest), "manifest_index": api.sha256(args.index)}
    for role, engine in ROLES:
        records[engine], paths[engine] = {}, {}
        for order in api.EXPECTED_QUADRATURES:
            path = getattr(args, f"{role.replace('-', '_')}_q{order}")
            paths[engine][order] = path
            records[engine][order] = api._read_json(path, f"{engine} q{order}")
            hashes[f"{engine}_q{order}"] = api.sha256(path)
    return records, paths, hashes


def _verify_and_compare(args: argparse.Namespace, api: Any, manifest: dict, records: dict, paths: dict) -> dict:
    orders = api.EXPECTED_QUADRATURES
    rust_receipts = {q: getattr(args, f"rust_receipt_q{q}") for q in orders}
    provenance = validate_provenance(
        root=api.ROOT, authorization_path=args.authorization_record, gate_path=args.pre_run_gate,
        environment_path=args.campaign_environment, sequence_path=args.pilot_sequence,
        manifest_path=args.manifest, index_path=args.index, boundary_audit_path=args.boundary_load_audit,
        result_paths=paths, receipt_paths=rust_receipts,
        records=records,
    )
    boundary = api._read_json(args.boundary_load_audit, "boundary-load audit")
    report = api.compare_pilot(manifest, api.sha256(args.manifest), records, boundary_audit=boundary)
    report["provenance"] = provenance
    return report


def _input_hashes(args: argparse.Namespace, hashes: dict[str, str], api: Any) -> dict[str, str]:
    labels = (
        ("authorization_record", args.authorization_record), ("pre_run_gate", args.pre_run_gate),
        ("campaign_environment", args.campaign_environment), ("pilot_sequence", args.pilot_sequence),
        ("boundary_load_audit", args.boundary_load_audit),
    )
    for label, path in labels:
        hashes[label] = api.sha256(path)
    for order in api.EXPECTED_QUADRATURES:
        hashes[f"rust_receipt_q{order}"] = api.sha256(getattr(args, f"rust_receipt_q{order}"))
    return hashes


def _write_report(path: Path, report: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    temp.replace(path)


def main(argv: list[str] | None, api: Any) -> int:
    args = _build_parser(api).parse_args(argv)
    hashes: dict[str, str] = {}
    try:
        manifest = api._validate_manifest(args.manifest, args.index)
        records, paths, hashes = _load_outputs(args, api)
        report = _verify_and_compare(args, api, manifest, records, paths)
        report["input_sha256"] = _input_hashes(args, hashes, api)
    except (ProvenanceError, OSError, KeyError, TypeError, ValueError) as error:
        report = {
            "schema": "fieldcraft_h0_pilot_comparison_v1", "status": "refused",
            "case": api.EXPECTED_CASE, "level": api.EXPECTED_LEVEL,
            "quadrature_orders": list(api.EXPECTED_QUADRATURES), "gates": {},
            "failures": [str(error)], "input_sha256": hashes,
        }
        _write_report(args.output, report)
        print(json.dumps({"status": "refused", "output": str(args.output), "failed_gates": 1}, sort_keys=True))
        return 2
    _write_report(args.output, report)
    print(json.dumps({"status": report["status"], "output": str(args.output), "failed_gates": len(report["failures"])}, sort_keys=True))
    return 0 if report["status"] == "passed" else 1
