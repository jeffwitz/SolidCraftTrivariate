"""Relative field errors against the archived SolidCraft STEP FEM."""

import argparse
import csv
import json
from pathlib import Path
import numpy as np
from cycle_report import compare

SOURCES = {
    "M6": ["fem-short", "fem-probe-1.5"],
    "M5": ["fem-short", "fem-probe-1.5"],
    "M4": ["fem-probe-1.5", "fem-probe-2.0"],
    "M": ["fem-probe-1.5", "fem-probe-2.0"],
}


def load(k, tag):
    return json.loads(Path(f"{k}-{tag}.json").read_text())


def errors(k, tag, a, b):
    regions = {"cycle": slice(48), "holes": slice(48, None)}
    if k == "M5":
        regions["six"] = slice(60, 66)
    assert np.array_equal(a["sites"], b["sites"])
    return compare(k, tag, a, b, regions)


def cases(k):
    yield "transfer-6-8"
    if k == "M6":
        yield "hybrid-transfer-2-3-6-8"
        yield "hybrid-transfer-1-3-6-8"
        yield "hybrid-transfer-1-3-6-12"
        return
    if k == "M5":
        yield "short-6-8"
    if k != "M":
        for h in ["2", "1", "0.5"] if k == "M5" else ["2", "1"]:
            yield f"transfer-local{h}-6-3"
        if k == "M5":
            yield "transfer-local1-6-5"
            yield "graded-local2-6-3"
    for h in {"M": ["2"], "M4": ["2", "1"], "M5": ["2", "1", "0.5"]}[k]:
        yield f"strip-transfer-{h}-3-6-8"
    if k == "M5":
        yield "strip-transfer-1-3-6-12"
        yield "strip-transfer-1-5-6-8"
        yield "strip-graded-2-3-6-8"
        yield "bounded-transfer-1-3-6-8"
    if k == "M":
        yield "bounded-transfer-2-3-6-8"


def rows(include_replays=True):
    for k, refs in SOURCES.items():
        for ref in refs:
            b = load(k, ref)
            for tag in cases(k):
                if not include_replays and "-local" in tag:
                    continue
                a = load(k, tag)
                metrics = errors(k, tag, a, b)
                s = a["stats"][0]
                extra = {
                    name: s.get(name)
                    for name in (
                        "marked",
                        "added",
                        "passes",
                        "touched",
                        "mark_spans",
                        "close_spans",
                        "tensor",
                    )
                }
                if "-local" in tag:
                    extra.update(passes=s["rounds"] - 1, touched=None)
                yield dict(
                    reference=ref,
                    **metrics,
                    reduced=a.get("reduced"),
                    leaves=s.get("elements", s["spans"]),
                    residual=a["residual"],
                    **extra,
                )


def sensitivity():
    for k, (fine, other) in SOURCES.items():
        yield dict(reference=fine, **errors(k, other, load(k, other), load(k, fine)))


def received(directory):
    for path in sorted(directory.glob("*.json")):
        k, tag = path.stem.split("-", 1)
        if "local" not in tag:
            continue
        a, b = load(k, tag), json.loads(path.read_text())
        assert a["ndof"] == b["ndof"]
        yield errors(k, tag, a, b)


def write(name, items):
    rows = list(items)
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with open(name, "w") as out:
        w = csv.DictWriter(out, fieldnames=keys, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--without-replays",
        action="store_true",
        help="omit runs using the supplied external prototype",
    )
    args = parser.parse_args()
    write("fields.csv", rows(not args.without_replays))
    write("sensitivity.csv", sensitivity())
    original = Path("raffinement_local/resultats")
    if original.is_dir() and not args.without_replays:
        write("replay.csv", received(original))
