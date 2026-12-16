#!/usr/bin/env python3
"""Exercise the same operation rows supplied to the desktop forms.

Usage: python3 scripts/headless_plugin/design_tree.py WORKSPACE KERNEL_CLI
Prepare an isolated WORKSPACE with build.sh and empty_document.py.
"""
import math
from pathlib import Path
import subprocess
import sys

import runop
from curved_edges import build, sketches
from individual_edges import ROOT, HEIGHT, SIZE, command, check_body, exercise, inspect_plugin


def call(doc, tag, steps, save=None, expected_error=None):
    code, _, results, error = runop.run(str(doc), str(save) if save else None, steps, tag)
    if expected_error:
        assert code and expected_error in str(error), (tag, code, error)
        return
    if code:
        raise RuntimeError(f"{tag}: {error}")
    return results[-1]["result"]


def read(doc):
    return call(doc, "tree-list", [runop.plugin("design-tree", {})])["operations"]


def edit(row, **values):
    return runop.plugin(row["entry"], {**row["params"], **values})


def audit(doc):
    script = Path(__file__).resolve().parents[1] / "check_native_feature_document.py"
    subprocess.run([sys.executable, str(script), str(doc), "--companion", str(ROOT / "companion"),
                    "--kernel", sys.argv[2], "--json", str(doc.with_suffix(".audit.json"))],
                   check=True)


def main():
    inspect_plugin()
    _, steps, area, ids, length, turn = next(s for s in sketches() if s[0] == "round")
    source, _, edges = build("tree-source", steps, area)
    edge = next(e for e in edges if abs(e["mid"][2] - HEIGHT) < 1e-6
                and e["length"] > math.dist(e["start"], e["end"]) + 1e-6)

    def expected(h, r):
        # Parallel strip area at offset d is length*d - turn*d**2/2.
        return area * h - length * (1 - math.pi / 4) * r**2 + turn * (5 / 3 - math.pi / 2) * r**3 / 2

    initial = ROOT / "tree-filleted.sc"
    exercise(source, edge, "fillet", ids, expected(HEIGHT, SIZE), length,
             tangent=True, save=str(initial))
    before = initial.read_bytes()
    base, rim = read(initial)
    assert base["entry"] == "tree-height" and rim["entry"] == "tree-fillet"
    assert rim["params"]["radius_mm"] == SIZE
    taller, changed = ROOT / "tree-taller.sc", ROOT / "tree-edited.sc"
    h, radius = HEIGHT + 2, SIZE / 2
    call(initial, "height", [edit(base, height_mm=h)], taller)
    fresh, same = read(taller)
    assert fresh["params"]["height_mm"] == h
    assert same["target"] == rim["target"] and same["params"]["radius_mm"] == SIZE
    call(taller, "stale", [edit(rim, radius_mm=radius)], expected_error="périmé")
    call(taller, "bad-radius", [edit(same, radius_mm=h * 2)], expected_error="Rejeu refusé")
    assert read(taller) == [fresh, same]
    call(taller, "resize", [edit(same, radius_mm=radius)], changed)
    last = read(changed)[1]
    assert last["params"]["radius_mm"] == radius and last["target"] == rim["target"]
    rc, _, rows, err = runop.run(str(changed), None, [command("inspect.measure")], "verify", False)
    assert not rc, err
    check_body(rows[-1], expected(h, radius), 1e-5)
    assert initial.read_bytes() == before
    for doc in (initial, taller, changed):
        audit(doc)
    linked = ROOT / "tree-linked.sc"
    call(initial, "publish", [runop.plugin("publish-dimensions", {})], linked)
    call(linked, "bound", [edit(rim, radius_mm=radius)], expected_error="Cotes publiées")
    assert read(linked) == [base, rim]


if __name__ == "__main__":
    main()
