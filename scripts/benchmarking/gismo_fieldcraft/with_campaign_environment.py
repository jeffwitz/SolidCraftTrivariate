#!/usr/bin/env python3
"""Run one child process with protocol thread controls and a local CPU pin."""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

from campaign_environment import THREAD_CONTROLS, canonical_bytes, sha256


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_MANIFEST = ROOT / "tests/references/gismo_elasticity/campaign_environment.json"


def load_manifest(path: Path) -> dict:
    report = json.loads(path.read_bytes())
    digest = report.pop("manifest_sha256", None)
    if digest != sha256(canonical_bytes(report)):
        raise ValueError("campaign environment manifest digest is invalid")
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--cpu", type=int, help="highest-capacity logical CPU; default: first available in the frozen class")
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command:
        parser.error("a child command is required after --")
    report = load_manifest(args.manifest)
    candidates = report["cpu"]["highest_capacity_logical_cpu_ids"]
    available = set(os.sched_getaffinity(0))
    cpu = args.cpu if args.cpu is not None else next((item for item in candidates if item in available), None)
    if cpu is None or cpu not in candidates or cpu not in available:
        raise SystemExit(f"requested CPU {cpu!r} is not an available highest-capacity logical CPU")
    os.sched_setaffinity(0, {cpu})
    if os.sched_getaffinity(0) != {cpu}:
        raise SystemExit("failed to apply a process-local single-CPU affinity")
    child_env = os.environ.copy()
    child_env.update(THREAD_CONTROLS)
    os.execvpe(command[0], command, child_env)
    return 127


if __name__ == "__main__":
    raise SystemExit(main())
