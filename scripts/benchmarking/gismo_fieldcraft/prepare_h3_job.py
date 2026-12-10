#!/usr/bin/env python3
"""Prepare the frozen FieldCraft h3 q16 job without running a solver."""

from __future__ import annotations

import argparse
import copy
import hashlib
import itertools
import json
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT / "tests/references/gismo_elasticity"
SOURCE_JOB = BASE / "mechanical_jobs/fieldcraft_x64_y64_h2_q16.json"
SOURCE_MODEL = ROOT / "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json"
H2_BOUNDARY_AUDIT = BASE / "boundary_load_audit.json"
OUTPUT_JOB = BASE / "mechanical_jobs/fieldcraft_x64_y64_h3_q16.json"
SOURCE_HASHES = {
    SOURCE_JOB: "8e9bed4d60b71c51ea3de1170f5f85b0655798953e0beec53d9187f2d5de6372",
    SOURCE_MODEL: "82fb0d3f7a0977a47c705886d13632900dc62429be572231fc4f152a38688e09",
    H2_BOUNDARY_AUDIT: "de2d4f5c66bf734b061230188da6c065c852f7d96de790c6cfb0cecd9a0ff524",
}


class JobPreparationError(ValueError):
    """The reference job or its selected design boundary is not admissible."""


def _read(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise JobPreparationError(f"cannot read {path}: {exc}") from exc
    if not isinstance(value, dict):
        raise JobPreparationError(f"{path} must contain a JSON object")
    return value


def _leaf_key(entry: dict[str, Any]) -> tuple[str, int, tuple[int, int, int]]:
    root = entry.get("root")
    level = entry.get("level")
    index = entry.get("index")
    if (not isinstance(root, str) or not root or isinstance(level, bool)
            or not isinstance(level, int) or not isinstance(index, list)
            or len(index) != 3 or any(isinstance(v, bool) or not isinstance(v, int) for v in index)):
        raise JobPreparationError("refinement entry has invalid root, level, or index")
    return root, level, tuple(index)


def _expected_step(roots: list[str], level: int, width: int) -> list[dict[str, Any]]:
    return [
        {"root": root, "level": level, "index": list(index)}
        for root in roots
        for index in itertools.product(range(width), repeat=3)
    ]


def _validate_h2_plan(job: dict[str, Any]) -> list[str]:
    if job.get("schema") != "solidcraft_mechanical_job_v1":
        raise JobPreparationError("source must be a solidcraft_mechanical_job_v1 job")
    if job.get("order") != 16 or job.get("formulation") != "displacement":
        raise JobPreparationError("source job must use displacement formulation at q16")
    plan = job.get("plan")
    if not isinstance(plan, dict) or plan.get("schema") != "adaptive_refinement_plan_v1":
        raise JobPreparationError("source job has no supported octree plan")
    steps = plan.get("steps")
    if plan.get("max_depth") != 2 or not isinstance(steps, list) or len(steps) != 2:
        raise JobPreparationError("source job must be the frozen full-octree h2 plan")
    root_rows = steps[0].get("refine") if isinstance(steps[0], dict) else None
    h1_rows = steps[1].get("refine") if isinstance(steps[1], dict) else None
    if not isinstance(root_rows, list) or not isinstance(h1_rows, list):
        raise JobPreparationError("source h2 plan steps must contain refine arrays")
    roots = [_leaf_key(row)[0] for row in root_rows if isinstance(row, dict)]
    if len(roots) != 10 or len(set(roots)) != 10:
        raise JobPreparationError("h2 plan must refine each of the ten source blocks once")
    expected_root = [(root, 0, (0, 0, 0)) for root in roots]
    actual_root = [_leaf_key(row) for row in root_rows if isinstance(row, dict)]
    if actual_root != expected_root:
        raise JobPreparationError("h2 root refinement differs from the frozen source topology")
    expected_h1 = {(root, 1, index) for root in roots for index in itertools.product(range(2), repeat=3)}
    actual_h1 = [_leaf_key(row) for row in h1_rows if isinstance(row, dict)]
    if len(actual_h1) != 80 or set(actual_h1) != expected_h1:
        raise JobPreparationError("h2 second step is not the complete 80-cell octree partition")
    return roots


def _validate_boundary_selection(job: dict[str, Any], model: dict[str, Any], audit: dict[str, Any]) -> None:
    supports = job.get("supports")
    loads = job.get("loads")
    if not isinstance(supports, list) or len(supports) != 1 or not isinstance(loads, list) or len(loads) != 1:
        raise JobPreparationError("the FieldCraft job must have one support and one traction selector")
    support = supports[0]
    load = loads[0]
    expected_selectors = (
        (support.get("select"), 0.0, "support"),
        (load.get("select"), 50.0, "load"),
    )
    for selector, coordinate, name in expected_selectors:
        if (not isinstance(selector, dict) or selector.get("feature") != "outer/profile"
                or selector.get("plane") != {"axis": 1, "coordinate_mm": coordinate}):
            raise JobPreparationError(f"{name} selector must resolve outer/profile at y={coordinate:g} mm")
    if support.get("components") != [0, 1, 2] or load.get("vector_mpa") != [6.25, 0, 0]:
        raise JobPreparationError("support components or traction differs from the fixed FieldCraft problem")

    face_index = {(row.get("block"), row.get("side")) for row in model.get("design_faces", [])
                  if isinstance(row, dict) and row.get("feature") == "outer/profile"}
    entry = audit.get("entries", {}).get("x64_y64_h2")
    if not isinstance(entry, dict):
        raise JobPreparationError("h2 independent boundary audit is missing x64_y64_h2")
    grouped: dict[str, set[tuple[str, str]]] = {}
    for kind in ("support", "load"):
        rows = entry.get(kind, {}).get("faces")
        if not isinstance(rows, list):
            raise JobPreparationError(f"boundary audit {kind} faces are missing")
        pairs = set()
        for row in rows:
            if not isinstance(row, dict) or not isinstance(row.get("patch"), str) or not isinstance(row.get("side"), str):
                raise JobPreparationError(f"boundary audit {kind} contains an invalid face identity")
            root = row["patch"].split("/", 1)[0]
            pairs.add((root, row["side"]))
        grouped[kind] = pairs
    if len(grouped["support"]) != 5 or len(grouped["load"]) != 1:
        raise JobPreparationError("audited source selection must resolve five support faces and one loaded face")
    if not grouped["support"].issubset(face_index) or not grouped["load"].issubset(face_index):
        raise JobPreparationError("audited boundary faces do not resolve to outer/profile design faces")
    integral = entry.get("q16_surface_integral")
    expected = integral.get("expected") if isinstance(integral, dict) else None
    measured = expected.get("area_mm2") if isinstance(expected, dict) else None
    resultant = expected.get("resultant_n") if isinstance(expected, dict) else None
    if not isinstance(integral, dict) or integral.get("all_relative_errors_le_1e-10") is not True:
        raise JobPreparationError("independent q16 boundary integral audit did not pass")
    if not isinstance(measured, (int, float)) or abs(measured - 320.0) > 1e-8:
        raise JobPreparationError("independent h2 surface audit does not confirm the 320 mm2 loaded area")
    if not isinstance(resultant, list) or len(resultant) != 3 or abs(resultant[0] - 2000.0) > 1e-6 or any(abs(v) > 1e-6 for v in resultant[1:]):
        raise JobPreparationError("independent h2 surface audit does not confirm the +2000 N x-resultant")


def build_h3_job(source_job: dict[str, Any], model: dict[str, Any], audit: dict[str, Any]) -> dict[str, Any]:
    """Return the h3 q16 job after validating its h2 parent and boundary inputs."""
    roots = _validate_h2_plan(source_job)
    _validate_boundary_selection(source_job, model, audit)
    result = copy.deepcopy(source_job)
    plan = result["plan"]
    plan["max_depth"] = 3
    plan["max_cells"] = 10240
    plan["steps"].append({"refine": _expected_step(roots, level=2, width=4)})
    if len(plan["steps"][2]["refine"]) != 640:
        raise JobPreparationError("internal h3 plan generation error")
    return result


def canonical_bytes(job: dict[str, Any]) -> bytes:
    return (json.dumps(job, indent=2, ensure_ascii=False) + "\n").encode("utf-8")


def prepare(output: Path = OUTPUT_JOB) -> str:
    for path, expected in SOURCE_HASHES.items():
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise JobPreparationError(f"frozen preparation input hash differs for {path}")
    source = _read(SOURCE_JOB)
    model = _read(SOURCE_MODEL)
    audit = _read(H2_BOUNDARY_AUDIT)
    payload = canonical_bytes(build_h3_job(source, model, audit))
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_bytes(payload)
    return hashlib.sha256(payload).hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUTPUT_JOB)
    args = parser.parse_args()
    digest = prepare(args.output)
    print(f"prepared h3 q16 job: {args.output}")
    print(f"sha256: {digest}")
    print("no geometry construction, mechanics assembly, or solver invocation was performed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
