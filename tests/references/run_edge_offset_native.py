#!/usr/bin/env python3
"""Bridge the frozen JSON corpus to the public Rust offset API runner."""
import argparse
import json
import subprocess
import tempfile
from fractions import Fraction as F
from math import lcm
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
CORPUS = Path(__file__).with_name("offset_corpus.json")


def integer_scaled_controls(controls):
    parsed = [[F(x) for x in row] for row in controls]
    denominator = lcm(*(value.denominator for row in parsed for value in row))
    return [[str(int(value * denominator)) for value in row] for row in parsed]


def native_input(corpus):
    lines, omitted = [], []
    for case in corpus["cases"] + corpus.get("refusal_cases", []):
        if "controls" not in case:
            omitted.append(case["id"])
            continue
        controls = integer_scaled_controls(case["controls"])
        fields = [case["id"], str(case["degree"]), *case["domain"], case["offset"],
                  case.get("orientation", "left"), case.get("approximation_budget_mm", "1/1000"),
                  str(case.get("max_subdivision_depth", 12))]
        fields += [",".join(row) for row in controls]
        lines.append("\t".join(fields))
    return "\n".join(lines) + "\n", omitted


def parse_output(stdout):
    results = []
    for line in stdout.splitlines():
        fields = line.split("\t")
        if fields[1] == "refused":
            reasons = fields[2].split("|")
            results.append({"case_id": fields[0], "kind": "Refused", "reason": reasons[-1],
                            "exact_reason": reasons[0]})
            continue
        if fields[1] not in ("exact", "approx"):
            raise ValueError(f"unknown native outcome: {line}")
        if fields[1] == "approx":
            count = int(fields[2])
            spans = []
            cursor = 5
            for _ in range(count):
                degree = int(fields[cursor].split("=", 1)[1])
                interval = fields[cursor + 1].split("=", 1)[1].split(":", 1)
                error = fields[cursor + 2].split("=", 1)[1]
                cursor += 3
                controls = []
                while cursor < len(fields) and not fields[cursor].startswith("degree="):
                    controls.append(fields[cursor].split(","))
                    cursor += 1
                spans.append({"degree": degree, "interval": interval,
                              "error_bound_mm": error, "controls": controls})
            results.append({"case_id": fields[0], "kind": "CertifiedApproximation",
                            "approximation": {"reported_bound_mm": fields[3], "method": fields[4],
                                               "spans": spans}})
            continue
        count = int(fields[2])
        spans = []
        cursor = 4
        for _ in range(count):
            if not fields[cursor].startswith("degree=") or not fields[cursor + 1].startswith("interval="):
                raise ValueError(f"malformed span record: {line}")
            degree = int(fields[cursor].split("=", 1)[1])
            interval = fields[cursor + 1].split("=", 1)[1].split(":", 1)
            cursor += 2
            controls = []
            while cursor < len(fields) and not fields[cursor].startswith("degree="):
                controls.append(fields[cursor].split(","))
                cursor += 1
            spans.append({"degree": degree, "interval": interval, "controls": controls})
        results.append({"case_id": fields[0], "kind": "Exact", "spans": spans,
                        "exact_controls": spans[0]["controls"] if len(spans) == 1 else None,
                        "certificate_identity": fields[3]})
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--corpus", default=str(CORPUS))
    parser.add_argument("--output", help="optional JSON results destination")
    parser.add_argument("--binary", help="already-built Rust runner; otherwise cargo run is used")
    parser.add_argument("--no-build", action="store_true", help="require --binary")
    args = parser.parse_args()
    corpus = json.loads(Path(args.corpus).read_text())
    payload, omitted = native_input(corpus)
    if omitted:
        raise ValueError(f"corpus entries lack Bezier controls: {omitted}")
    with tempfile.NamedTemporaryFile("w", suffix=".tsv", encoding="utf-8") as temp:
        temp.write(payload)
        temp.flush()
        if args.binary:
            command = [args.binary, temp.name]
        else:
            if args.no_build:
                parser.error("--no-build requires --binary")
            command = ["cargo", "run", "--quiet", "--example", "edge_offset_oracle", "--", temp.name]
        completed = subprocess.run(command, cwd=ROOT, check=True, text=True, capture_output=True)
    report = {"schema": "planar-offset-native-results-v1", "cases": parse_output(completed.stdout),
              "omitted": omitted}
    rendered = json.dumps(report, indent=2) + "\n"
    if args.output:
        Path(args.output).write_text(rendered)
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()
