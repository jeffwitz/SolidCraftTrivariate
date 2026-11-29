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
    for case in corpus["cases"]:
        if "controls" not in case:
            omitted.append(case["id"])
            continue
        controls = integer_scaled_controls(case["controls"])
        fields = [case["id"], str(case["degree"]), *case["domain"], case["offset"],
                  case.get("orientation", "left")]
        fields += [",".join(row) for row in controls]
        lines.append("\t".join(fields))
    return "\n".join(lines) + "\n", omitted


def parse_output(stdout):
    results = []
    for line in stdout.splitlines():
        fields = line.split("\t")
        if fields[1] == "refused":
            results.append({"case_id": fields[0], "kind": "Refused", "reason": fields[2]})
            continue
        if fields[1] != "exact":
            raise ValueError(f"unknown native outcome: {line}")
        count = int(fields[2])
        controls = []
        cursor = 4
        for _ in range(count):
            if not fields[cursor].startswith("degree=") or not fields[cursor + 1].startswith("interval="):
                raise ValueError(f"malformed span record: {line}")
            cursor += 2
            while cursor < len(fields) and not fields[cursor].startswith("degree="):
                controls.append(fields[cursor].split(","))
                cursor += 1
        results.append({"case_id": fields[0], "kind": "Exact", "exact_controls": controls,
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
