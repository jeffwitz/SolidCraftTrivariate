#!/usr/bin/env python3
"""Verify the frozen FieldCraft recipe-to-model rebuild without a solve."""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any


INPUT_REVISION = "8f9639ebc8ab888918dc3722b052476c25911287"
EXPECTED_BINARY_SHA256 = "55c179ac42c3880682c80de843b745b35fda41b4f0aa4138924eba7189238ed8"
CASES = {
    "x64_y64": (
        "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.recipe.json",
        "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json",
        "5dc34f4b0a41efe68a4bb7886695b7a2c36d7edc41686956591a486412ff6971",
        "82fb0d3f7a0977a47c705886d13632900dc62429be572231fc4f152a38688e09",
    ),
    "x40_y80": (
        "docs/site/data/fieldcraft_x40_y80/fieldcraft_x40_y80.recipe.json",
        "docs/site/data/fieldcraft_x40_y80/fieldcraft_x40_y80.model.json",
        "7cd26167c2354110dd867709e80a97bb472a8220d54f8a4a51a2c16ee44be2cb",
        "ea1b7b4c23f053824dbaf50624a7d4842f6333181806bba2ca8e99f5383faa08",
    ),
    "x80_y40": (
        "docs/site/data/fieldcraft_x80_y40/fieldcraft_x80_y40.recipe.json",
        "docs/site/data/fieldcraft_x80_y40/fieldcraft_x80_y40.model.json",
        "56b129e5557f9980045f34b7abf1d7ff84f962f11864e5fe14d4daf75e07f6ea",
        "0550567e45d3a33d8a0b1c0d0b80b70706047e78507b590662ef069ad5ea3a9a",
    ),
    "x50_y74": (
        "docs/site/data/fieldcraft_x50_y74/fieldcraft_x50_y74.recipe.json",
        "docs/site/data/fieldcraft_x50_y74/fieldcraft_x50_y74.model.json",
        "c60db6b353933a7055386cfe7d2ebc153be54d534357e04573a265513187173f",
        "c30d5f13dd53b3aa9e239b6ce02989269e50d905962cbfa727ac79e6cc46eb39",
    ),
    "x51_y74": (
        "docs/site/data/fieldcraft_x51_y74/fieldcraft_x51_y74.recipe.json",
        "docs/site/data/fieldcraft_x51_y74/fieldcraft_x51_y74.model.json",
        "b33b5b247294ce177dbcffe5510eba0f35a4314d205e0e1df121653a486fe7a4",
        "a8235e58da852af1e949f4a4c73bf0440fa5c219c1880495e9248e43d6f6ac15",
    ),
}


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def require_source_revision(root: Path) -> None:
    ancestor = subprocess.run(
        ["git", "merge-base", "--is-ancestor", INPUT_REVISION, "HEAD"],
        cwd=root,
        check=False,
        capture_output=True,
        text=True,
    )
    if ancestor.returncode != 0:
        raise RuntimeError("worktree HEAD is not based on the frozen Rust source revision")
    unchanged = subprocess.run(
        ["git", "diff", "--quiet", INPUT_REVISION, "HEAD", "--", "src", "plugins", "Cargo.lock"],
        cwd=root,
        check=False,
    )
    if unchanged.returncode != 0:
        raise RuntimeError("production sources or Cargo.lock differ from the frozen source revision")
    for command in (
        ["git", "diff", "--quiet", "--", "src", "plugins", "Cargo.lock"],
        ["git", "diff", "--cached", "--quiet", "--", "src", "plugins", "Cargo.lock"],
    ):
        working_tree = subprocess.run(command, cwd=root, check=False)
        if working_tree.returncode != 0:
            raise RuntimeError("uncommitted production changes or Cargo.lock changes are present")


def verify(root: Path, binary: Path) -> dict[str, Any]:
    require_source_revision(root)
    binary_bytes = binary.read_bytes()
    binary_sha = sha256(binary_bytes)
    if binary_sha != EXPECTED_BINARY_SHA256:
        raise ValueError(f"Rust binary SHA mismatch: expected {EXPECTED_BINARY_SHA256}, got {binary_sha}")

    records = []
    with tempfile.TemporaryDirectory(prefix="fieldcraft-recipe-rebuild-") as temporary:
        output_root = Path(temporary)
        for case, (recipe_rel, model_rel, recipe_sha, model_sha) in CASES.items():
            recipe = root / recipe_rel
            model = root / model_rel
            recipe_bytes = recipe.read_bytes()
            model_bytes = model.read_bytes()
            if sha256(recipe_bytes) != recipe_sha or sha256(model_bytes) != model_sha:
                raise ValueError(f"tracked recipe/model SHA mismatch for {case}")
            rebuilt_path = output_root / f"{case}.model.json"
            started = time.monotonic()
            result = subprocess.run(
                [str(binary), "build", str(recipe), str(rebuilt_path)],
                cwd=root,
                check=False,
                capture_output=True,
                text=True,
            )
            elapsed = time.monotonic() - started
            if result.returncode != 0:
                raise RuntimeError(f"recipe build failed for {case}: {result.stdout}\n{result.stderr}")
            rebuilt_bytes = rebuilt_path.read_bytes()
            if rebuilt_bytes != model_bytes:
                raise ValueError(f"rebuilt model bytes differ from the frozen model for {case}")
            records.append({
                "case": case,
                "recipe_sha256": recipe_sha,
                "tracked_model_sha256": model_sha,
                "rebuilt_model_sha256": sha256(rebuilt_bytes),
                "byte_identical": True,
                "rebuild_seconds": elapsed,
            })

    return {
        "status": "recipe_rebuild_gate_passed",
        "frozen_input_revision": INPUT_REVISION,
        "production_sources_match_frozen_revision": True,
        "rust_binary_sha256": binary_sha,
        "mechanical_solve_performed": False,
        "cases": records,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[3])
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args(argv)
    result = verify(args.root.resolve(), args.binary.resolve())
    rendered = json.dumps(result, sort_keys=True, indent=2) + "\n"
    if args.report is not None:
        report_path = args.report if args.report.is_absolute() else args.root / args.report
        report_path.parent.mkdir(parents=True, exist_ok=True)
        report_path.write_text(rendered)
    print(json.dumps(result, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
