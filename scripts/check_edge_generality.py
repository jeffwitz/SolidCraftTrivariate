#!/usr/bin/env python3
"""Reject newly added fixture-specific edge-treatment recognition in Rust production code."""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys

FORBIDDEN_IDENTIFIERS = re.compile(
    r"\b(?:filleted_bracket_v1|parameterized_bracket_v1|inside_fillet)\b"
)
VECTOR_NAME = r"(?:h|control|point|homogeneous)"
COORDINATE = rf"(?:{VECTOR_NAME}\s*\[\s*[0-2]\s*\]|i128::from\(\s*{VECTOR_NAME}\s*\[\s*[0-2]\s*\]\s*\))"
WEIGHT = rf"(?:{VECTOR_NAME}\s*\[\s*3\s*\]|i128::from\(\s*{VECTOR_NAME}\s*\[\s*3\s*\]\s*\))"
NUMBER = r"-?(?:\d+(?:\.\d*)?|\.\d+)"
FIXED_COORDINATE = re.compile(
    rf"{COORDINATE}\s*(?:==|!=)\s*(?:{NUMBER}\s*\*\s*{WEIGHT}|{NUMBER})"
)
LOCAL_HELPER = re.compile(
    r"^\s*(?:(?:pub(?:\([^)]*\))?|unsafe|async|const)\s+)*"
    r"fn\s+(?:gcd|lcm|cross|bernstein)[A-Za-z0-9_]*\s*\("
)


def classify_added_line(line: str, path: str = "") -> list[str]:
    """Return policy violations in one added Rust source line."""
    reasons = []
    if FORBIDDEN_IDENTIFIERS.search(line):
        reasons.append("fixture-specific schema or face identity")
    if FIXED_COORDINATE.search(line):
        reasons.append("fixed homogeneous coordinate comparison")
    # Arithmetic belongs to the shared exact module and its submodules.
    # Feature-local copies remain forbidden.
    shared_exact = path == "src/exact.rs" or path.startswith("src/exact/")
    if not shared_exact and LOCAL_HELPER.search(line):
        reasons.append("new local gcd/lcm/cross/Bernstein helper")
    return reasons


def is_production_rust(path: str) -> bool:
    return path.endswith(".rs") and (
        path.startswith("src/")
        or re.match(r"^plugins/[^/]+/src/", path) is not None
    )


def scan_patch(patch: str) -> list[tuple[str, str, list[str]]]:
    violations: list[tuple[str, str, list[str]]] = []
    current_path = ""
    for line in patch.splitlines():
        if line.startswith("diff --git "):
            match = re.match(r"diff --git a/(.*?) b/(.*)", line)
            current_path = match.group(2) if match else ""
            continue
        if not is_production_rust(current_path):
            continue
        if line.startswith("+") and not line.startswith("+++"):
            added = line[1:]
            reasons = classify_added_line(added, current_path)
            if reasons:
                violations.append((current_path, added, reasons))
    return violations


def git_output(*args: str) -> str:
    result = subprocess.run(
        ["git", *args], check=True, text=True, stdout=subprocess.PIPE
    )
    return result.stdout.strip()


def check_repository(base_ref: str) -> int:
    try:
        merge_base = git_output("merge-base", base_ref, "HEAD")
        patch = subprocess.run(
            ["git", "diff", "--no-ext-diff", "--unified=0", merge_base, "--",
             "src", "plugins"],
            check=True,
            text=True,
            stdout=subprocess.PIPE,
        ).stdout
    except (subprocess.CalledProcessError, FileNotFoundError) as error:
        print(f"cannot compare edge-generality changes against {base_ref!r}: {error}", file=sys.stderr)
        return 2

    violations = scan_patch(patch)
    if violations:
        for path, line, reasons in violations:
            print(f"{path}: {', '.join(reasons)}: +{line}", file=sys.stderr)
        return 1
    print(
        "edge-generality ratchet passed: no fixture-specific admission, fixed "
        "homogeneous coordinate, or local arithmetic helper was added"
    )
    print(
        "Existing legacy occurrences are tracked for removal; this check only "
        "prevents new production additions."
    )
    return 0


def self_test() -> int:
    cases = [
        ("fn gcd_i128(a: i128) {}", True),
        ("pub(crate) fn cross_product(a: V, b: V) {}", True),
        ("fn bernstein_bound() {}", True),
        ('let family = "filleted_bracket_v1";', True),
        ("if i128::from(h[2]) == 40 * i128::from(h[3]) {}", True),
        ("if h[0] == 0 {}", True),
        ("fn edge_frame(a: V, b: V) {}", False),
        ("if extent == 40 * weight {}", False),
        ("let schema = request.schema;", False),
    ]
    for source, expected_violation in cases:
        actual = bool(classify_added_line(source))
        if actual != expected_violation:
            print(f"self-test failed for {source!r}: {actual}", file=sys.stderr)
            return 1
    patch = """diff --git a/src/new.rs b/src/new.rs
index 0000000..1111111 100644
--- a/src/new.rs
+++ b/src/new.rs
@@ -0,0 +1 @@
+if h[2] == 40 * h[3] {}
diff --git a/tests/new.rs b/tests/new.rs
index 0000000..1111111 100644
--- a/tests/new.rs
+++ b/tests/new.rs
@@ -0,0 +1 @@
+fn gcd_test() {}
"""
    scanned = scan_patch(patch)
    if len(scanned) != 1 or scanned[0][0] != "src/new.rs":
        print(f"self-test failed for production-path filtering: {scanned!r}", file=sys.stderr)
        return 1
    canonical_patch = """diff --git a/src/exact.rs b/src/exact.rs
index 0000000..1111111 100644
--- a/src/exact.rs
+++ b/src/exact.rs
@@ -0,0 +1 @@
+pub fn gcd_i128(a: i128, b: i128) -> u128 { 1 }
"""
    if scan_patch(canonical_patch):
        print("self-test failed for canonical exact helper module", file=sys.stderr)
        return 1
    scope_cases = (
        ("src/exact/polynomial.rs", True),
        ("src/exact/vector.rs", True),
        ("src/edge_ops/polynomial.rs", False),
    )
    for path, allowed in scope_cases:
        blocked = bool(classify_added_line("pub(crate) fn bernstein_to_power() {}", path))
        if blocked == allowed:
            print(f"self-test failed for shared polynomial scope: {path}", file=sys.stderr)
            return 1
    count = len(cases) + len(scope_cases) + 2  # Two patch checks above.
    print(f"edge-generality self-test passed: {count} cases")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--base-ref", default=os.environ.get("EDGE_GENERALITY_BASE", "origin/main"))
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        return self_test()
    return check_repository(args.base_ref)


if __name__ == "__main__":
    raise SystemExit(main())
