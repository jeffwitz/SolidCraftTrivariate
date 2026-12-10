#!/usr/bin/env python3
"""Prepare and run the frozen FieldCraft h0 Rust/G+Smo r2 comparison.

`--preflight` verifies all pinned inputs and writes the two q-specific jobs and
a command plan. It never invokes a solver. `--execute` additionally requires
the committed r2 sequence and input-manifest hashes and executes only the
q16/q32 commands in that plan.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[3]
SCRIPT_RELATIVE = Path("scripts/benchmarking/gismo_fieldcraft/run_h0_r2.py")
SEQUENCE_RELATIVE = Path("docs/results/rust-gismo-fieldcraft-h0-r2-resume.md")
PRIOR_SEQUENCE_RELATIVE = Path("docs/results/rust-gismo-fieldcraft-h0-r2.md")
INPUT_MANIFEST_RELATIVE = Path("tests/references/gismo_elasticity/fieldcraft_h0_r2_inputs.json")
OUTPUT_RELATIVE = Path("docs/results/rust-gismo-fieldcraft-h0-r2")
COMPARATOR_RELATIVE = Path("scripts/benchmarking/gismo_fieldcraft/compare_h0_r2.py")
ORDERS = (16, 32)
SCHEMA = "fieldcraft_h0_r2_inputs_v1"
PLAN_SCHEMA = "fieldcraft_h0_r2_preflight_v1"
REQUIRED_BUNDLE_FILES = {
    "geometry.xml",
    "geometry-map.json",
    "analysis-map.json",
    "boundary-map.json",
    "source-manifest.json",
    "export-audit.json",
}
REQUIRED_INPUTS = {
    "source_model": "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json",
    "mechanical_job": "tests/references/mechanical_jobs/fieldcraft_bracket_hex_pa5.json",
    "h0_manifest": "tests/references/gismo_elasticity/manifests/fieldcraft_x64_y64_h0.json",
    "manifest_index": "tests/references/gismo_elasticity/manifests/index.json",
    "boundary_audit": "tests/references/gismo_elasticity/boundary_load_audit.json",
    "mapper_audit": "tests/references/gismo_elasticity/gismo_mapper_audit.json",
}
REQUIRED_BINARIES = {"rust_cli", "rust_kf", "gismo"}


class R2Error(RuntimeError):
    """An r2 input, preflight or execution gate failed."""


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def read_json(path: Path, label: str) -> dict[str, Any]:
    try:
        value = json.loads(path.read_bytes())
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as error:
        raise R2Error(f"cannot read {label}: {error}") from error
    if not isinstance(value, dict):
        raise R2Error(f"{label} must be a JSON object")
    return value


def _resolve(root: Path, value: str, label: str) -> Path:
    if not isinstance(value, str) or not value:
        raise R2Error(f"{label} path is missing")
    path = Path(value)
    return path if path.is_absolute() else root / path


def _recorded_file(root: Path, manifest: dict[str, Any], key: str) -> tuple[Path, str]:
    records = manifest.get("inputs")
    record = records.get(key) if isinstance(records, dict) else None
    if not isinstance(record, dict):
        raise R2Error(f"input manifest is missing input {key}")
    path = _resolve(root, record.get("path"), f"input {key}")
    expected = record.get("sha256")
    if not isinstance(expected, str) or not re.fullmatch(r"[0-9a-f]{64}", expected):
        raise R2Error(f"input manifest has an invalid SHA-256 for {key}")
    if not path.is_file() or sha256_file(path) != expected:
        raise R2Error(f"pinned input hash mismatch: {key}")
    return path.resolve(), expected


def _verify_inputs(root: Path, manifest: dict[str, Any]) -> dict[str, dict[str, str]]:
    if manifest.get("schema") != SCHEMA:
        raise R2Error("unsupported r2 input manifest schema")
    verified: dict[str, dict[str, str]] = {}
    for key, expected_path in REQUIRED_INPUTS.items():
        path, digest = _recorded_file(root, manifest, key)
        if path != (root / expected_path).resolve():
            raise R2Error(f"r2 input {key} points to a different file than the frozen protocol")
        verified[key] = {"path": expected_path, "sha256": digest}

    # These are the same inputs used by the audited selector translation.
    for key, relative in (
        ("source_model", "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json"),
        ("mechanical_job", "tests/references/mechanical_jobs/fieldcraft_bracket_hex_pa5.json"),
        ("h0_manifest", "tests/references/gismo_elasticity/manifests/fieldcraft_x64_y64_h0.json"),
        ("boundary_audit", "tests/references/gismo_elasticity/boundary_load_audit.json"),
        ("mapper_audit", "tests/references/gismo_elasticity/gismo_mapper_audit.json"),
    ):
        if verified[key]["path"] != relative:
            raise R2Error(f"unexpected pinned path for {key}")

    binaries = manifest.get("binaries")
    if not isinstance(binaries, dict) or set(binaries) != REQUIRED_BINARIES:
        raise R2Error("r2 manifest must pin exactly rust_cli, rust_kf, and gismo binaries")
    for name in sorted(REQUIRED_BINARIES):
        record = binaries[name]
        if not isinstance(record, dict):
            raise R2Error(f"r2 manifest has no executable record for {name}")
        path = _resolve(root, record.get("path"), f"binary {name}")
        expected = record.get("sha256")
        if (
            not path.is_file()
            or not os.access(path, os.X_OK)
            or not isinstance(expected, str)
            or not re.fullmatch(r"[0-9a-f]{64}", expected)
            or sha256_file(path) != expected
        ):
            raise R2Error(f"pinned executable hash mismatch: {name}")
        verified[f"binary:{name}"] = {"path": str(path.resolve()), "sha256": expected}

    return verified


def _verify_bundles(root: Path, manifest: dict[str, Any]) -> dict[str, dict[str, Any]]:
    bundles = manifest.get("bundles")
    if not isinstance(bundles, dict) or set(bundles) != {"q16", "q32"}:
        raise R2Error("r2 manifest must pin q16 and q32 bundles")
    verified: dict[str, dict[str, Any]] = {}
    for q in ORDERS:
        name = f"q{q}"
        record = bundles.get(name)
        if not isinstance(record, dict):
            raise R2Error(f"missing {name} bundle record")
        directory = _resolve(root, record.get("directory"), f"{name} bundle")
        files = record.get("files")
        if not isinstance(files, dict) or set(files) != REQUIRED_BUNDLE_FILES:
            raise R2Error(f"{name} bundle must pin exactly the six required files")
        actual_files: dict[str, str] = {}
        for filename in sorted(REQUIRED_BUNDLE_FILES):
            expected = files[filename]
            path = directory / filename
            if not isinstance(expected, str) or not path.is_file() or sha256_file(path) != expected:
                raise R2Error(f"{name} bundle file hash mismatch: {filename}")
            actual_files[filename] = expected
        verified[name] = {"directory": str(directory.resolve()), "files": actual_files}
    invariant_files = {"geometry.xml", "geometry-map.json", "boundary-map.json", "source-manifest.json"}
    if any(verified["q16"]["files"][name] != verified["q32"]["files"][name]
           for name in invariant_files):
        raise R2Error("q16 and q32 bundles differ in persistent geometry or topology maps")
    return verified


def _verify_scipy_references(root: Path, manifest: dict[str, Any], bundles: dict[str, dict[str, Any]]) -> dict[str, dict[str, Any]]:
    references = manifest.get("scipy_references")
    if not isinstance(references, dict) or set(references) != {"q16", "q32"}:
        raise R2Error("r2 manifest must pin the reusable SciPy q16 and q32 references")
    expected_manifest_sha = manifest["inputs"]["h0_manifest"]["sha256"]
    result: dict[str, dict[str, Any]] = {}
    for q in ORDERS:
        name = f"q{q}"
        record = references[name]
        if not isinstance(record, dict):
            raise R2Error(f"missing SciPy {name} reference")
        path = _resolve(root, record.get("path"), f"SciPy {name} reference")
        expected_sha = record.get("sha256")
        if (
            not path.is_file()
            or not isinstance(expected_sha, str)
            or sha256_file(path) != expected_sha
        ):
            raise R2Error(f"pinned SciPy {name} reference hash mismatch")
        output = read_json(path, f"SciPy {name} reference")
        recorded_bundle_files = output.get("bundle_file_sha256")
        if (
            output.get("quadrature_order") != q
            or output.get("manifest_sha256") != expected_manifest_sha
            or not isinstance(recorded_bundle_files, dict)
            or recorded_bundle_files.get(name) != bundles[name]["files"]
            or output.get("case") != "x64_y64"
            or output.get("level") != 0
            or output.get("mechanics_solved") is not True
        ):
            raise R2Error(f"SciPy {name} reference is not compatible with the exact r2 inputs")
        result[name] = {
            "path": str(path.resolve()),
            "sha256": expected_sha,
            "strain_energy_n_mm": output.get("strain_energy_n_mm"),
            "reused": True,
        }
    return result


def _verify_selector_and_prepare_jobs(root: Path) -> tuple[dict[str, Any], dict[str, bytes]]:
    sys.path.insert(0, str(ROOT / "scripts/benchmarking/gismo_fieldcraft"))
    import run_rust_h0_reference as rust_runner  # pylint: disable=import-outside-toplevel
    import run_scipy_h0_reference as gate  # pylint: disable=import-outside-toplevel

    audit, manifest, model = rust_runner._selector_context(root)
    support_feature, support_ids, _support_historical, _support_effective = rust_runner._audited_feature(
        audit, manifest, model, "support"
    )
    load_feature, load_ids, _load_historical, _load_effective = rust_runner._audited_feature(
        audit, manifest, model, "load"
    )
    if support_feature != "outer/profile" or load_feature != support_feature:
        raise R2Error("audited selector feature is not outer/profile")
    if len(support_ids) != 5 or len(load_ids) != 1:
        raise R2Error("r2 requires exactly five support faces and one loaded face")
    if (audit.get("expected_q16_load_integral") or {}).get("area_mm2") != 320.0:
        raise R2Error("audited load area differs from 320 mm2")
    if (audit.get("expected_q16_load_integral") or {}).get("resultant_n") != [2000.0, 0.0, 0.0]:
        raise R2Error("audited load resultant differs from +2000 N in x")
    if audit.get("fieldcraft_stiffness_assembled_or_solved") is not False:
        raise R2Error("boundary audit does not declare a solve-free input audit")

    job_path = root / gate.MECHANICAL_JOB_RELATIVE
    raw_job = job_path.read_bytes()
    jobs = {
        f"q{q}": rust_runner._job_bytes_at_order(raw_job, q, root=root)
        for q in ORDERS
    }
    for q, payload in ((16, jobs["q16"]), (32, jobs["q32"])):
        job = gate._read_json_bytes(payload, f"r2 q{q} job")
        if job.get("order") != q:
            raise R2Error(f"prepared r2 q{q} job has wrong quadrature")
        for group, expected_count in (("supports", 1), ("loads", 1)):
            records = job.get(group)
            if not isinstance(records, list) or len(records) != expected_count:
                raise R2Error(f"prepared q{q} job has unexpected {group} selection count")
            selector = records[0].get("select", {})
            if selector.get("feature") != "outer/profile":
                raise R2Error(f"prepared q{q} {group} selector was not mapped to outer/profile")

    original = gate._read_json_bytes(raw_job, "historical mechanical job")
    effective_job = gate._read_json_bytes(jobs["q16"], "prepared q16 job")
    expected_support_plane = audit["effective_selector"]["support_plane"]
    expected_load_plane = audit["effective_selector"]["load_plane"]
    if (
        original["supports"][0]["select"]["plane"] != expected_support_plane
        or original["loads"][0]["select"]["plane"] != expected_load_plane
        or effective_job["loads"][0].get("vector_mpa") != audit["effective_selector"]["traction_mpa"]
    ):
        raise R2Error("prepared support/load job differs from audited planes or traction")

    selector_report = {
        "source_feature": audit["historical_job_fixture"]["source_feature"],
        "effective_feature": support_feature,
        "support_face_count": len(support_ids),
        "support_faces": [list(item) for item in sorted(support_ids)],
        "load_face_count": len(load_ids),
        "load_faces": [list(item) for item in sorted(load_ids)],
        "loaded_area_mm2": 320.0,
        "resultant_n": [2000.0, 0.0, 0.0],
    }
    return selector_report, jobs


def build_plan(root: Path, input_manifest_path: Path, expected_input_sha256: str | None) -> tuple[dict[str, Any], dict[str, bytes]]:
    raw_manifest = input_manifest_path.read_bytes()
    actual_input_sha = sha256_bytes(raw_manifest)
    if expected_input_sha256 is not None and actual_input_sha != expected_input_sha256:
        raise R2Error("r2 input-manifest SHA-256 differs from the requested pin")
    input_manifest = read_json(input_manifest_path, "r2 input manifest")
    verified_inputs = _verify_inputs(root, input_manifest)
    bundles = _verify_bundles(root, input_manifest)
    scipy = _verify_scipy_references(root, input_manifest, bundles)
    selectors, jobs = _verify_selector_and_prepare_jobs(root)

    binaries = input_manifest["binaries"]
    manifest_path = root / REQUIRED_INPUTS["h0_manifest"]
    model_path = root / REQUIRED_INPUTS["source_model"]
    commands: dict[str, dict[str, list[str]]] = {}
    for q in ORDERS:
        label = f"q{q}"
        job_path = OUTPUT_RELATIVE / label / "mechanical-job.json"
        commands[label] = {
            "rust_kf": [str(binaries["rust_kf"]["path"]), "--r2", str(manifest_path), label, str(OUTPUT_RELATIVE / label / "rust-kf.json")],
            "rust_solve": [str(binaries["rust_cli"]["path"]), "solve-job", str(model_path), str(job_path), str(OUTPUT_RELATIVE / label / "rust-solve.json")],
            "gismo": [str(binaries["gismo"]["path"]), "--bundle", bundles[label]["directory"], "--quadrature-order", str(q), "--output", str(OUTPUT_RELATIVE / label / "gismo.json"), "--run-r2"],
            "gismo_validate": [str(binaries["gismo"]["path"]), "--bundle", bundles[label]["directory"], "--quadrature-order", str(q), "--output", str(OUTPUT_RELATIVE / label / "gismo-validation.json"), "--validate-only"],
        }

    plan = {
        "schema": PLAN_SCHEMA,
        "status": "preflight_passed_no_solver_invoked",
        "input_manifest_path": str(input_manifest_path.resolve()),
        "input_manifest_sha256": actual_input_sha,
        "inputs": verified_inputs,
        "bundles": bundles,
        "scipy_references": scipy,
        "selectors": selectors,
        "prepared_jobs": {
            label: {"relative_path": str(OUTPUT_RELATIVE / label / "mechanical-job.json"), "sha256": sha256_bytes(payload)}
            for label, payload in jobs.items()
        },
        "commands": commands,
    }
    return plan, jobs


def _write_new(path: Path, payload: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        descriptor = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
    except FileExistsError as error:
        raise R2Error(f"refusing to overwrite existing r2 output: {path}") from error
    with os.fdopen(descriptor, "wb") as stream:
        stream.write(payload)
        stream.flush()
        os.fsync(stream.fileno())


def preflight(root: Path, input_manifest: Path, expected_input_sha256: str | None) -> dict[str, Any]:
    plan, jobs = build_plan(root, input_manifest, expected_input_sha256)
    output_root = root / OUTPUT_RELATIVE
    targets = [output_root / label / "mechanical-job.json" for label in jobs]
    targets.append(output_root / "preflight-plan.json")
    if any(path.exists() or path.is_symlink() for path in targets):
        raise R2Error("r2 preflight outputs already exist; refusing to overwrite")
    for label, payload in jobs.items():
        path = output_root / label / "mechanical-job.json"
        _write_new(path, payload)
    plan_path = output_root / "preflight-plan.json"
    _write_new(plan_path, _canonical_plan_bytes(plan))
    for label in jobs:
        argv = plan["commands"][label]["gismo_validate"]
        output_path = output_root / label / "gismo-validation.json"
        _run_stage(root, label, "gismo-validation", argv, output_path)
        _validate_gismo_preflight_output(root, label, plan, output_path)
    return plan


def _git_output(root: Path, *args: str) -> bytes:
    completed = subprocess.run(["git", *args], cwd=root, check=False, capture_output=True)
    if completed.returncode:
        raise R2Error(f"git {' '.join(args)} failed: {completed.stderr.decode(errors='replace').strip()}")
    return completed.stdout


def _committed_file(root: Path, relative: Path, expected_sha256: str) -> bytes:
    path = root / relative
    if not path.is_file() or sha256_file(path) != expected_sha256:
        raise R2Error(f"working file differs from its required committed SHA: {relative}")
    _git_output(root, "ls-files", "--error-unmatch", relative.as_posix())
    committed = _git_output(root, "show", f"HEAD:{relative.as_posix()}")
    if committed != path.read_bytes():
        raise R2Error(f"required r2 file is not committed at HEAD: {relative}")
    diff = subprocess.run(["git", "diff", "--quiet", "HEAD", "--", relative.as_posix()], cwd=root, check=False)
    if diff.returncode != 0:
        raise R2Error(f"required r2 file has uncommitted changes: {relative}")
    return committed


def _sequence_value(sequence: bytes, field: str) -> str:
    match = re.search(rb"(?m)^" + re.escape(field.encode()) + rb":\s*([0-9a-f]{64})\s*$", sequence)
    if not match:
        raise R2Error(f"r2 sequence is missing {field}")
    return match.group(1).decode("ascii")


def verify_execute_gate(root: Path, input_manifest: Path, sequence_sha256: str, input_sha256: str) -> str:
    if not re.fullmatch(r"[0-9a-f]{64}", sequence_sha256) or not re.fullmatch(r"[0-9a-f]{64}", input_sha256):
        raise R2Error("execute requires valid protocol and input-manifest SHA-256 pins")
    sequence = _committed_file(root, SEQUENCE_RELATIVE, sequence_sha256)
    prior_sequence_sha = _sequence_value(sequence, "Prior r2 protocol SHA-256")
    _committed_file(root, PRIOR_SEQUENCE_RELATIVE, prior_sequence_sha)
    if _sequence_value(sequence, "Input manifest SHA-256") != input_sha256:
        raise R2Error("committed r2 sequence pins a different input manifest")
    runner_sha = _sequence_value(sequence, "Runner SHA-256")
    comparator_sha = _sequence_value(sequence, "Comparator SHA-256")
    plan_sha = _sequence_value(sequence, "Preflight plan SHA-256")
    if runner_sha != sha256_file(root / SCRIPT_RELATIVE):
        raise R2Error("committed r2 sequence pins a different runner")
    if comparator_sha != sha256_file(root / COMPARATOR_RELATIVE):
        raise R2Error("committed r2 sequence pins a different comparator")
    relative_input = input_manifest.relative_to(root)
    _committed_file(root, relative_input, input_sha256)
    _committed_file(root, SCRIPT_RELATIVE, runner_sha)
    _committed_file(root, COMPARATOR_RELATIVE, comparator_sha)
    _committed_file(root, OUTPUT_RELATIVE / "preflight-plan.json", plan_sha)
    for label in ("q16", "q32"):
        validation_sha = _sequence_value(sequence, f"G+Smo {label} validate-only SHA-256")
        _committed_file(root, OUTPUT_RELATIVE / label / "gismo-validation.json", validation_sha)
    reused_sha = _sequence_value(sequence, "Reused q16 Rust K/F SHA-256")
    _committed_file(root, OUTPUT_RELATIVE / "q16" / "rust-kf.json", reused_sha)
    return reused_sha


def _declared_output(root: Path, argv: list[str]) -> Path:
    if "--output" in argv:
        index = argv.index("--output")
        if index + 1 >= len(argv):
            raise R2Error("generated command has --output without a path")
        raw = Path(argv[index + 1])
    else:
        if not argv:
            raise R2Error("generated command is empty")
        raw = Path(argv[-1])
    return raw if raw.is_absolute() else root / raw


def _verify_reused_rust_kf(root: Path, plan: dict[str, Any], expected_sha256: str) -> None:
    output = root / OUTPUT_RELATIVE / "q16" / "rust-kf.json"
    if not output.is_file() or output.is_symlink() or sha256_file(output) != expected_sha256:
        raise R2Error("the committed q16 Rust K/F artifact differs from the frozen partial run")
    record = read_json(output, "reused q16 Rust K/F result")
    expected = {
        "schema": "rust_gismo_fieldcraft_h0_assembly_v1",
        "execution_protocol": "fieldcraft_h0_r2",
        "case": "x64_y64",
        "level": 0,
        "quadrature_order": 16,
        "source_manifest_sha256": plan["inputs"]["h0_manifest"]["sha256"],
        "source_model_sha256": plan["inputs"]["source_model"]["sha256"],
        "assembly_binary_sha256": plan["inputs"]["binary:rust_kf"]["sha256"],
        "mechanics_solved": False,
        "patch_count": 10,
        "scalar_dof_count": 171,
        "vector_dof_count": 513,
    }
    if any(record.get(key) != value for key, value in expected.items()):
        raise R2Error("the q16 Rust K/F artifact is not the pinned unsolved h0 assembly")
    logs = root / OUTPUT_RELATIVE / "q16"
    for name in ("rust_kf.stdout.log", "rust_kf.stderr.log"):
        if not (logs / name).is_file() or (logs / name).is_symlink():
            raise R2Error("the q16 Rust K/F execution logs are incomplete")


def _canonical_plan_bytes(plan: dict[str, Any]) -> bytes:
    return (json.dumps(plan, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()


def _validate_gismo_preflight_output(
    root: Path, label: str, plan: dict[str, Any], output_path: Path
) -> None:
    record = read_json(output_path, f"G+Smo {label} validation")
    order = int(label.removeprefix("q"))
    manifest_path = root / REQUIRED_INPUTS["h0_manifest"]
    manifest = read_json(manifest_path, "pinned h0 manifest")
    expected = {
        "case": "x64_y64",
        "level": 0,
        "quadrature_order_per_direction": order,
        "status": "input_validated_no_mechanics",
        "mechanics_assembled_or_solved": False,
        "solver_invoked": False,
        "binary_sha256": plan["inputs"]["binary:gismo"]["sha256"],
    }
    if any(record.get(key) != value for key, value in expected.items()):
        raise R2Error(f"G+Smo {label} validation metadata differs from the frozen h0 input")
    if record.get("command_argv") != plan["commands"][label]["gismo_validate"]:
        raise R2Error(f"G+Smo {label} validation command differs from the pinned preflight command")
    if record.get("output_path") != plan["commands"][label]["gismo_validate"][-2]:
        raise R2Error(f"G+Smo {label} validation output path differs from the pinned preflight command")
    if record.get("geometry") != {
        "patch_count": 10, "interface_count": 11, "external_side_count": 38,
    }:
        raise R2Error(f"G+Smo {label} geometry counts differ from the qualified h0 complex")
    space = record.get("analysis_space", {})
    if (space.get("degree") != "Q2 x Q2 x Q2" or space.get("continuity") != "C0"
            or space.get("scalar_dofs") != 171 or space.get("vector_dofs") != 513):
        raise R2Error(f"G+Smo {label} analysis space differs from the frozen h0 Q2 C0 space")
    boundary = record.get("boundary", {})
    for kind, manifest_key, count in (("support", "support_faces", 5), ("load", "load_faces", 1)):
        selected = boundary.get(kind, {})
        actual = selected.get("faces")
        expected_faces = sorted(
            (face["patch"], face["side"])
            for face in manifest.get("frozen_boundary_sets", {}).get(manifest_key, [])
        )
        actual_faces = sorted((face.get("patch"), face.get("side")) for face in actual) if isinstance(actual, list) else []
        if (selected.get("face_count") != count or selected.get("identities_verified") is not True
                or actual_faces != expected_faces or selected.get("feature") != "outer/profile"):
            raise R2Error(f"G+Smo {label} {kind} face selection differs from the audited identities")


def _verify_preflight_outputs(
    root: Path, plan_path: Path, plan: dict[str, Any], jobs: dict[str, bytes]
) -> None:
    if not plan_path.is_file() or plan_path.read_bytes() != _canonical_plan_bytes(plan):
        raise R2Error("preflight plan differs from the plan recomputed from pinned inputs")
    for label, payload in jobs.items():
        job_path = root / OUTPUT_RELATIVE / label / "mechanical-job.json"
        if not job_path.is_file() or job_path.is_symlink() or job_path.read_bytes() != payload:
            raise R2Error(f"prepared {label} job differs from the exact pinned selector translation")
        validation = root / OUTPUT_RELATIVE / label / "gismo-validation.json"
        if not validation.is_file() or validation.is_symlink():
            raise R2Error(f"G+Smo {label} validation-only output is missing")
        _validate_gismo_preflight_output(root, label, plan, validation)


def _run_stage(root: Path, label: str, stage: str, argv: list[str], output_path: Path) -> None:
    log_root = root / OUTPUT_RELATIVE / label
    output_path.parent.mkdir(parents=True, exist_ok=True)
    log_root.mkdir(parents=True, exist_ok=True)
    stdout_path = log_root / f"{stage}.stdout.log"
    stderr_path = log_root / f"{stage}.stderr.log"
    if output_path.exists() or output_path.is_symlink() or stdout_path.exists() or stderr_path.exists():
        raise R2Error(f"refusing to overwrite an existing {label} {stage} artifact")
    env = os.environ.copy()
    env.update({
        "OMP_NUM_THREADS": "1",
        "OMP_DYNAMIC": "FALSE",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
    })
    completed = subprocess.run(argv, cwd=root, env=env, capture_output=True, check=False)
    _write_new(stdout_path, completed.stdout)
    _write_new(stderr_path, completed.stderr)
    if completed.returncode:
        raise R2Error(f"{label} {stage} exited with {completed.returncode}; see its captured logs")
    if not output_path.is_file() or output_path.is_symlink():
        raise R2Error(f"{label} {stage} did not publish its declared JSON output")
    read_json(output_path, f"{label} {stage} output")


def _run_plan(
    root: Path, plan: dict[str, Any], sequence_sha256: str,
    input_manifest_sha256: str, reused_rust_kf_sha256: str,
) -> None:
    if plan.get("schema") != PLAN_SCHEMA or plan.get("status") != "preflight_passed_no_solver_invoked":
        raise R2Error("recomputed r2 execution plan is invalid")
    for label in ("q16", "q32"):
        for stage in ("rust_kf", "rust_solve", "gismo"):
            argv = plan["commands"][label][stage]
            output_path = _declared_output(root, argv)
            if label == "q16" and stage == "rust_kf":
                _verify_reused_rust_kf(root, plan, reused_rust_kf_sha256)
                continue
            _run_stage(root, label, stage, argv, output_path)

    output_path = root / OUTPUT_RELATIVE / "comparison.json"
    stdout_path = root / OUTPUT_RELATIVE / "comparison.stdout.log"
    stderr_path = root / OUTPUT_RELATIVE / "comparison.stderr.log"
    if any(path.exists() or path.is_symlink() for path in (output_path, stdout_path, stderr_path)):
        raise R2Error("refusing to overwrite existing r2 comparison artifacts")
    argv = [
        sys.executable,
        str(root / COMPARATOR_RELATIVE),
        "--manifest", str(root / REQUIRED_INPUTS["h0_manifest"]),
        "--index", str(root / REQUIRED_INPUTS["manifest_index"]),
        "--boundary-load-audit", str(root / REQUIRED_INPUTS["boundary_audit"]),
        "--r2-input-manifest", str(root / INPUT_MANIFEST_RELATIVE),
        "--input-manifest-sha256", input_manifest_sha256,
        "--protocol-sha256", sequence_sha256,
        "--output", str(output_path),
    ]
    for q in ORDERS:
        label = f"q{q}"
        for option, filename in (("scipy", None), ("rust-assembly", "rust-kf.json"),
                                 ("rust-solve", "rust-solve.json"), ("gismo", "gismo.json")):
            source = Path(plan["scipy_references"][label]["path"]) if filename is None else (
                root / OUTPUT_RELATIVE / label / filename
            )
            argv.extend([f"--{option}-q{q}", str(source)])
    env = os.environ.copy()
    env.update({
        "OMP_NUM_THREADS": "1", "OMP_DYNAMIC": "FALSE",
        "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
    })
    completed = subprocess.run(argv, cwd=root, env=env, capture_output=True, check=False)
    _write_new(stdout_path, completed.stdout)
    _write_new(stderr_path, completed.stderr)
    if completed.returncode:
        raise R2Error("r2 comparison failed; inspect comparison.json and captured logs")
    report = read_json(output_path, "r2 comparison")
    if report.get("status") != "passed":
        raise R2Error("r2 comparison did not pass all frozen gates")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--preflight", action="store_true", help="verify pins and write prepared q16/q32 jobs only")
    mode.add_argument("--execute", action="store_true", help="execute the committed r2 q16/q32 plan")
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--input-manifest", type=Path, default=INPUT_MANIFEST_RELATIVE)
    parser.add_argument("--input-manifest-sha256")
    parser.add_argument("--sequence-sha256")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    root = args.root.resolve()
    input_manifest = args.input_manifest
    if not input_manifest.is_absolute():
        input_manifest = root / input_manifest
    if args.preflight:
        if args.sequence_sha256 is not None:
            raise R2Error("preflight does not accept a sequence hash; freeze the sequence after building the runner")
        plan = preflight(root, input_manifest, args.input_manifest_sha256)
        print(json.dumps({"status": plan["status"], "plan_sha256": sha256_file(root / OUTPUT_RELATIVE / "preflight-plan.json"), "selectors": plan["selectors"]}, sort_keys=True))
        return 0
    if args.sequence_sha256 is None or args.input_manifest_sha256 is None:
        raise R2Error("--execute requires --sequence-sha256 and --input-manifest-sha256")
    reused_rust_kf_sha = verify_execute_gate(
        root, input_manifest, args.sequence_sha256, args.input_manifest_sha256
    )
    plan, jobs = build_plan(root, input_manifest, args.input_manifest_sha256)
    _verify_preflight_outputs(root, root / OUTPUT_RELATIVE / "preflight-plan.json", plan, jobs)
    _run_plan(root, plan, args.sequence_sha256, args.input_manifest_sha256, reused_rust_kf_sha)
    print(json.dumps({"status": "r2_comparison_passed", "comparison": str(root / OUTPUT_RELATIVE / "comparison.json")}))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except R2Error as error:
        print(f"run_h0_r2: {error}", file=sys.stderr)
        raise SystemExit(2)
