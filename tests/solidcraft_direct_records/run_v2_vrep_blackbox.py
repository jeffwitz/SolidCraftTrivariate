"""Black-box check of v2 build/audit, with no production imports.

The build and audit commands are invoked as public CLI processes in a supplied
worktree. Design-B-rep export and legacy design-export refusals are separate,
pending checks; this runner does not claim to validate them.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PLAN = ROOT / "tests/solidcraft_direct_records/v2_cli_validation_plan.json"


def normalized_lineage(row: dict) -> tuple[str, str, str | None]:
    lineage = row.get("lineage")
    if not isinstance(lineage, dict) or not lineage.get("operation_id") or not lineage.get("role"):
        raise AssertionError(f"patch has incomplete lineage: {row}")
    return (lineage["operation_id"], lineage["role"], lineage.get("sketch_entity_id"))


def det3(a: list[Fraction], b: list[Fraction], c: list[Fraction]) -> Fraction:
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def q1_volume(block: dict) -> Fraction:
    """Integrate an affine-weight Q1 hex determinant exactly by Simpson rules."""
    if block.get("degrees") != [1, 1, 1] or len(block.get("controls", [])) != 8:
        raise AssertionError("the frozen polygon fixtures require eight Q1 controls per block")
    homogeneous = block["controls"]
    weights = {Fraction(point[3]) for point in homogeneous}
    if len(weights) != 1 or 0 in weights:
        raise AssertionError("control weights must be one nonzero constant per block")
    points = [[Fraction(value, point[3]) for value in point[:3]] for point in homogeneous]
    # Public model tensor order is i,j,k with k (the last parameter) fastest.
    def index(i: int, j: int, k: int) -> int:
        return (i * 2 + j) * 2 + k

    stations = (Fraction(0), Fraction(1, 2), Fraction(1))
    simpson = (Fraction(1, 6), Fraction(4, 6), Fraction(1, 6))
    integral = Fraction(0)
    for iu, u in enumerate(stations):
        for iv, v in enumerate(stations):
            for iw, w in enumerate(stations):
                point_derivatives = [[Fraction(0) for _ in range(3)] for _ in range(3)]
                for i in range(2):
                    for j in range(2):
                        for k in range(2):
                            point = points[index(i, j, k)]
                            basis = ((1 - v) if j == 0 else v) * ((1 - w) if k == 0 else w)
                            du_sign = -1 if i == 0 else 1
                            point_derivatives[0] = [x + du_sign * basis * y for x, y in zip(point_derivatives[0], point)]
                            basis = ((1 - u) if i == 0 else u) * ((1 - w) if k == 0 else w)
                            dv_sign = -1 if j == 0 else 1
                            point_derivatives[1] = [x + dv_sign * basis * y for x, y in zip(point_derivatives[1], point)]
                            basis = ((1 - u) if i == 0 else u) * ((1 - v) if j == 0 else v)
                            dw_sign = -1 if k == 0 else 1
                            point_derivatives[2] = [x + dw_sign * basis * y for x, y in zip(point_derivatives[2], point)]
                jacobian = det3(*point_derivatives)
                integral += simpson[iu] * simpson[iv] * simpson[iw] * jacobian
    if integral <= 0:
        raise AssertionError(f"non-positive oriented block volume: {integral}")
    return integral


def controls_volume(model: dict) -> Fraction:
    return sum((q1_volume(block) for block in model["blocks"]), Fraction(0))


def run_cli(worktree: Path, args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["cargo", "run", "--quiet", "--locked", "--offline", "--", *args],
        cwd=worktree,
        text=True,
        capture_output=True,
        check=False,
    )


def expected_lineage(case: dict) -> set[tuple[str, str, str | None]]:
    return {
        (row["operation_id"], row["role"], row.get("sketch_entity_id"))
        for row in case["expected_vrep_patch_lineage_keys"]
    }


def check_model(model: dict, audit: dict, case: dict, volume_scale: int = 1) -> dict:
    if model.get("schema") != "sketch_layers_v2":
        raise AssertionError(f"unexpected model schema: {model.get('schema')}")
    patches = model.get("design_faces")
    topology = model.get("topology")
    if not isinstance(patches, list) or not isinstance(topology, dict):
        raise AssertionError("model is missing V-rep patch lineage or topology")
    exterior = {tuple(row) for row in topology.get("exterior", [])}
    patch_owners = [(row.get("block"), row.get("side")) for row in patches]
    if None in patch_owners or len(set(patch_owners)) != len(patch_owners):
        raise AssertionError("V-rep exterior patches have missing or duplicate (block, side) owners")
    if set(patch_owners) != exterior:
        raise AssertionError("design_faces patch rows do not cover the V-rep exterior exactly once")
    actual_keys = {normalized_lineage(row) for row in patches}
    wanted = expected_lineage(case)
    if actual_keys != wanted:
        raise AssertionError(f"patch lineage key mismatch: missing={wanted-actual_keys}, extra={actual_keys-wanted}")
    if audit.get("status") != "valid":
        raise AssertionError(f"V-rep audit is not valid: {audit}")
    if audit.get("blocks") != len(model.get("blocks", [])):
        raise AssertionError("audit block count disagrees with model")
    if audit.get("exterior_sides") != len(exterior):
        raise AssertionError("audit exterior-side count disagrees with model")
    interfaces = topology.get("interfaces", [])
    if audit.get("shared_faces") != len(interfaces):
        raise AssertionError("audit shared-face count disagrees with model")
    audit_volume = Fraction(*audit["volume_exact_mm3"])
    model_volume = controls_volume(model)
    expected_volume = Fraction(case["expected_vrep_volume_mm3"]) * volume_scale
    if audit_volume != model_volume or model_volume != expected_volume:
        raise AssertionError(f"volume mismatch: audit={audit_volume}, controls={model_volume}, oracle={expected_volume}")
    return {
        "vrep_status": audit["status"],
        "blocks": len(model["blocks"]),
        "interfaces": len(interfaces),
        "vrep_exterior_patches": len(patches),
        "distinct_patch_lineage_keys": len(actual_keys),
        "lineage_keys": [list(key) for key in sorted(actual_keys)],
        "vrep_volume_exact_mm3": f"{model_volume.numerator}/{model_volume.denominator}",
        "design_brep_export": "not tested by build/audit runner",
    }


def run_case(worktree: Path, output: Path, case: dict, volume_scale: int = 1) -> dict:
    output.mkdir(parents=True, exist_ok=True)
    recipe_path = output / "recipe.json"
    model_path = output / "model.json"
    audit_path = output / "audit.json"
    recipe_path.write_text(json.dumps(case["recipe"], indent=2, sort_keys=True) + "\n")
    build = run_cli(worktree, ["build", str(recipe_path), str(model_path)])
    (output / "build.stdout.txt").write_text(build.stdout)
    (output / "build.stderr.txt").write_text(build.stderr)
    if build.returncode != 0 or not model_path.exists():
        raise RuntimeError(f"build failed for {case['id']}: exit={build.returncode}; see {output}")
    audit_result = run_cli(worktree, ["audit", str(model_path)])
    (output / "audit.stdout.txt").write_text(audit_result.stdout)
    (output / "audit.stderr.txt").write_text(audit_result.stderr)
    if audit_result.returncode != 0:
        raise RuntimeError(f"audit failed for {case['id']}: exit={audit_result.returncode}; see {output}")
    audit_path.write_text(json.dumps(json.loads(audit_result.stdout), indent=2, sort_keys=True) + "\n")
    model = json.loads(model_path.read_text())
    audit = json.loads(audit_result.stdout)
    audit_value = json.loads(audit_result.stdout)
    return {
        "id": case["id"],
        "recipe_relative_path": str(recipe_path.relative_to(output.parent)),
        "model_relative_path": str(model_path.relative_to(output.parent)),
        "audit_relative_path": str(audit_path.relative_to(output.parent)),
        "build_command": ["cargo", "run", "--quiet", "--locked", "--offline", "--", "build", "<recipe.json>", "<model.json>"],
        "build_exit_code": build.returncode,
        "audit_command": ["cargo", "run", "--quiet", "--locked", "--offline", "--", "audit", "<model.json>"],
        "audit_exit_code": audit_result.returncode,
        "recipe_sha256": hashlib.sha256(recipe_path.read_bytes()).hexdigest(),
        "model_sha256": hashlib.sha256(model_path.read_bytes()).hexdigest(),
        "audit_json_sha256": hashlib.sha256(audit_path.read_bytes()).hexdigest(),
        **check_model(model, audit_value, case, volume_scale),
    }


def transformed_case(case: dict, mode: str) -> tuple[dict, int]:
    variant = json.loads(json.dumps(case))
    recipe = variant["recipe"]
    loops = [recipe["outer"], *recipe["operations"]]
    volume_scale = 1
    if mode in ("cycle", "reverse"):
        for loop in loops:
            vertices, entity_ids = loop["vertices"], loop["entity_ids"]
            if mode == "cycle":
                loop["vertices"] = vertices[1:] + vertices[:1]
                loop["entity_ids"] = entity_ids[1:] + entity_ids[:1]
            else:
                loop["vertices"] = [vertices[0], *reversed(vertices[1:])]
                loop["entity_ids"] = list(reversed(entity_ids))
    else:
        def map_xy(point):
            x, y = point
            if mode == "translate":
                return [x + 37, y - 19]
            if mode == "rotate90":
                return [-y, x]
            if mode == "scale2":
                return [2 * x, 2 * y]
            raise ValueError(mode)
        for loop in loops:
            loop["vertices"] = [map_xy(point) for point in loop["vertices"]]
        if mode == "scale2":
            recipe["height_mm"] *= 2
            for operation in recipe["operations"]:
                operation["z_interval_mm"] = [2 * value for value in operation["z_interval_mm"]]
            volume_scale = 8
    variant["id"] = f"{case['id']}__{mode}"
    return variant, volume_scale



def run_missing_id_refusal(worktree: Path, output: Path, plan: dict) -> dict:
    case = plan["positive_cases"][0]
    recipe = json.loads(json.dumps(case["recipe"]))
    recipe["outer"].pop("entity_ids")
    output.mkdir(parents=True, exist_ok=True)
    recipe_path = output / "recipe.json"
    model_path = output / "sentinel-model.json"
    sentinel = b"previous-model-must-remain-byte-identical\n"
    recipe_path.write_text(json.dumps(recipe, indent=2, sort_keys=True) + "\n")
    model_path.write_bytes(sentinel)
    result = run_cli(worktree, ["build", str(recipe_path), str(model_path)])
    (output / "build.stdout.txt").write_text(result.stdout)
    (output / "build.stderr.txt").write_text(result.stderr)
    combined = result.stdout + "\n" + result.stderr
    if result.returncode == 0 or "LineageUnavailable" not in combined:
        raise AssertionError("missing v2 entity IDs did not produce typed LineageUnavailable")
    if model_path.read_bytes() != sentinel:
        raise AssertionError("typed v2 refusal changed the preexisting model output")
    return {"input": "v2 recipe with outer.entity_ids removed", "code": "LineageUnavailable",
            "command": ["cargo", "run", "--quiet", "--locked", "--offline", "--", "build", "<recipe.json>", "<model.json>"],
            "exit_status": result.returncode, "output_atomic": True,
            "recipe_relative_path": str(recipe_path.relative_to(output.parent)),
            "sentinel_relative_path": str(model_path.relative_to(output.parent)),
            "recipe_sha256": hashlib.sha256(recipe_path.read_bytes()).hexdigest(),
            "sentinel_sha256": hashlib.sha256(model_path.read_bytes()).hexdigest(),
            "stdout_relative_path": str((output / "build.stdout.txt").relative_to(output.parent)),
            "stdout_sha256": hashlib.sha256((output / "build.stdout.txt").read_bytes()).hexdigest(),
            "stderr_relative_path": str((output / "build.stderr.txt").relative_to(output.parent)),
            "stderr_sha256": hashlib.sha256((output / "build.stderr.txt").read_bytes()).hexdigest(),
            "legacy_v1_design_export": "not tested; public design-export command unavailable"}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cli-worktree", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    args.output_dir = args.output_dir.resolve()
    args.cli_worktree = args.cli_worktree.resolve()
    plan = json.loads(PLAN.read_text())
    results = []
    invariance = []
    for case in plan["positive_cases"]:
        base = run_case(args.cli_worktree, args.output_dir / case["id"], case)
        results.append(base)
        for mode in ("cycle", "reverse", "translate", "rotate90", "scale2"):
            variant, volume_scale = transformed_case(case, mode)
            variant_result = run_case(args.cli_worktree, args.output_dir / variant["id"], variant, volume_scale)
            if variant_result["distinct_patch_lineage_keys"] != base["distinct_patch_lineage_keys"]:
                raise AssertionError(f"lineage key count changed under {mode} for {case['id']}")
            invariance.append({"case": case["id"], "transform": mode, **variant_result})
    source_head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=args.cli_worktree, text=True, capture_output=True, check=True).stdout.strip()
    source_diff = subprocess.run(["git", "diff", "--binary"], cwd=args.cli_worktree, capture_output=True, check=True).stdout
    source_diff_sha256 = hashlib.sha256(source_diff).hexdigest()
    report = {
        "protocol": str(PLAN.relative_to(ROOT)),
        "source": {"git_head": source_head, "worktree_diff_sha256": source_diff_sha256,
                   "source_dirty": bool(source_diff), "measurement_scope": "public CLI only; production source not inspected by oracle"},
        "tested_scope": "public CLI V-rep build/audit only; design-B-rep export and v1 refusal pending",
        "cli_worktree": str(args.cli_worktree.resolve()),
        "cases": results,
        "invariance_variants": invariance,
        "negative_v2_missing_ids": run_missing_id_refusal(
            args.cli_worktree, args.output_dir / "negative-v2-missing-entity-ids", plan),
        "legacy_v1_design_export_refusal": "not tested; public design-B-rep export command not implemented",
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    (args.output_dir / "vrep_report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
