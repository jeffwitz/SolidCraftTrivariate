#!/usr/bin/env python3
"""Summarize cargo-nextest JUnit output as a reproducible top-20 report."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

from validation_state import environment_state, repo_root, source_state, toolchain_state


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--junit", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = repo_root()
    test_cases = []
    document = ET.parse(args.junit)
    for case in document.iter("testcase"):
        try:
            seconds = float(case.attrib.get("time", "0"))
        except ValueError:
            seconds = 0.0
        test_cases.append({
            "name": case.attrib.get("name", ""),
            "suite": case.attrib.get("classname", ""),
            "seconds": seconds,
            "result": "failed" if list(case) and any(
                child.tag in {"failure", "error"} for child in list(case)
            ) else "passed",
        })
    test_cases.sort(key=lambda item: (-item["seconds"], item["suite"], item["name"]))
    try:
        nextest = subprocess.run(["cargo", "nextest", "--version"], cwd=root,
                                 check=True, text=True, stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT).stdout.strip()
    except (OSError, subprocess.CalledProcessError) as error:
        nextest = f"unavailable: {error}"
    report = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "command": "cargo nextest run --locked --offline --junit build/test-profile/junit.xml",
        "source": source_state(root),
        "toolchain": toolchain_state(),
        "cargo_nextest": nextest,
        "environment": environment_state(),
        "test_count": len(test_cases),
        "sum_test_seconds": sum(item["seconds"] for item in test_cases),
        "top_20": test_cases[:20],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        "# Top 20 slowest Rust tests\n\n"
        f"- Commit: `{report['source']['head_commit']}`\n"
        f"- Source tree SHA-256: `{report['source']['source_tree_sha256']}`\n"
        f"- Tests in JUnit: {report['test_count']}\n"
        f"- Sum of per-test durations: {report['sum_test_seconds']:.2f} s\n"
        f"- cargo-nextest: `{nextest}`\n"
        f"- Generated: {report['generated_at']}\n\n"
        "| Rank | Seconds | Test | Suite | Result |\n|---:|---:|---|---|---|\n"
        + "\n".join(
            f"| {index} | {item['seconds']:.3f} | `{item['name']}` | "
            f"`{item['suite']}` | {item['result']} |"
            for index, item in enumerate(report["top_20"], 1)
        )
        + "\n",
        encoding="utf-8",
    )
    args.output.with_suffix(".json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"Wrote {args.output} and {args.output.with_suffix('.json')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
