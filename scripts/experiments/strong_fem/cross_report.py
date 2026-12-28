"""Report both recipes under the pre-selected crossing protocol."""

import argparse
from level_report import compare, checks, points, REFERENCE, CHECK
from leaf_report import load, write
from cross_sites import GROUPS, probes
from cross_body import verify

FINAL = "nested-4-8"
PREV = "nested-3-8"
QUAD = "nested-4-12"
CONTROL = "aligned-4-8"


def report():
    tests = []
    metrics = []
    sites = []
    for k in ("diameter", "chord"):
        d = verify(k)
        data = {
            t: load(k, t)
            for t in (REFERENCE, CHECK, "nested-2-8", PREV, FINAL, QUAD, CONTROL)
        }
        rows = {
            t: compare(d, k, t, a, data[REFERENCE], GROUPS, probes)
            for t, a in data.items()
        }
        for t, a in data.items():
            if "stats" in a:
                rows[t]["shared"] = a["stats"][1]["shared"]
        metrics.extend(rows.values())
        tests.extend(checks(k, rows, GROUPS, FINAL, PREV, QUAD))
        sites.extend(points(k, data, GROUPS, FINAL, CONTROL))
    write("fields.csv", metrics)
    write("criteria.csv", tests)
    write("sites.csv", sites)
    print("Checks", len(tests), "misses", [r for r in tests if not r["passed"]])


def reference():
    k = "chord"
    d = verify(k)
    fine = load(k, "fem-probe-0.6")
    rows = []
    for tag in ("fem-probe-0.6", REFERENCE, FINAL, CONTROL):
        row = compare(d, k, tag, load(k, tag), fine, GROUPS, probes)
        rows.append(row)
    write("reference.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--supplement", action="store_true")
    args = parser.parse_args()
    report()
    if args.supplement:
        reference()
