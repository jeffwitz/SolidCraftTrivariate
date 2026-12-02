#!/usr/bin/env python3
"""Run an explicit, small list of exact Rust integration-test cases."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys

from validation_state import repo_root


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target-dir", required=True, type=Path)
    parser.add_argument("--manifest", required=True, type=Path)
    args = parser.parse_args()
    root = repo_root()
    manifest_path = root / args.manifest
    cases = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not isinstance(cases, list) or not cases:
        parser.error("manifest must be a non-empty array of {target, test}")
    for index, case in enumerate(cases, 1):
        if not isinstance(case, dict) or not case.get("target") or not case.get("test"):
            parser.error(f"invalid test case at manifest index {index - 1}")
        command = [
            "cargo", "test", "--locked", "--offline", "--release",
            "--target-dir", str(args.target_dir), "--test", case["target"],
            case["test"], "--", "--exact",
        ]
        print(f"[T1 {index}/{len(cases)}] {case['target']}::{case['test']}", flush=True)
        result = subprocess.run(command, cwd=root, check=False)
        if result.returncode:
            print(f"T1 case failed with exit {result.returncode}: {case['target']}::{case['test']}",
                  file=sys.stderr)
            return result.returncode
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
