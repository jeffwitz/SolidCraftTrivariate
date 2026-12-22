"""Reproduce the two historical obstructions or verify the new retained grids. Offline tests, not a host editor."""

import argparse
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import fixed_grid
from probes import inputs
from through_sections import audit_route, probe, reference, run


def load(p):
    return json.loads(p.read_bytes(), parse_float=Q)


def old_grid(original, design, work, cli, retained=False):
    # Compare an independent fresh insertion with the refused edit. Never
    # deliver this other feature as a replacement for the existing one.
    request = work / "request.json"
    if retained:
        raw = json.loads((work / "native.json").read_bytes())["section"]["base"]
        del raw["retained_axial_spans"]
        request.write_text(json.dumps(raw))
    else:
        assert (work / "refusal").read_text() == "station edit changes topology or face ownership"
        assert not (work / "native.step").exists() and not (work / "native.json").exists()
    assert load(request) == design
    report = run(cli, "compile-station-solid", request, work / "fresh.json")
    assert report["certificate"]["condition"] == "certified"
    a, b = original["body"], load(work / "fresh.json")["body"]
    assert a.keys() == b.keys()
    for key in a.keys() - {"parents"}:
        assert a[key] == b[key], key
    shifts = set()
    cells = 0
    k = original["section"]["replay"]["limit"]
    assert k == 50 and design["frame"] is None
    h = Q(design["law"]["length"]) - 1
    for p, q in zip(a["parents"], b["parents"], strict=True):
        assert p["id"] == q["id"] and p["degrees"] == q["degrees"]
        assert p["shape"][:2] == q["shape"][:2] and p["knots"][:2] == q["knots"][:2]
        shifts.add((p["shape"][2] - 1, q["shape"][2] - 1))
        cells += fixed_grid.check(p, h, k)
    ((before, after),) = shifts
    assert before != after
    print(
        "  retained vs fresh axial spans" if retained else "  unchanged revision; fresh axial spans",
        before,
        "->",
        after,
        "fixed-grid check:",
        cells,
        "closed spans, kappa <",
        k,
        flush=True,
    )
    return before, after, cells


def successful(original, design, work, source, occt):
    new = load(work / "native.json")
    assert original["uuid"] == new["uuid"] and original["context"] == new["context"]
    assert (
        original["body_digest"] != new["body_digest"]
        and design == new["section"]["base"]
    )
    # Compare the complete homogeneous deformation, allowing one positive
    # normalization factor per parent. No single-point normalization.
    a, b = original["body"], new["body"]
    assert a.keys() == b.keys()
    for k in a.keys() - {"parents"}:
        assert a[k] == b[k], k
    h = Q(design["law"]["length"]) - 1
    for p, q in zip(a["parents"], b["parents"], strict=True):
        assert p.keys() == q.keys()
        for k in p.keys() - {"controls"}:
            assert p[k] == q[k], k
        common = Q(q["controls"][0][3], p["controls"][0][3])
        assert common > 0
        for x, y in zip(p["controls"], q["controls"], strict=True):
            assert [
                x[0] * common,
                x[1] * common,
                x[2] * common * (h + 1) / h,
                x[3] * common,
            ] == y
    ideal = reference(json.loads((source / "section.json").read_bytes()))
    ideal[0] *= float((h + 1) / h)
    ideal[3] = (h + 1) / 2
    # The authored through extents are not the station length. Only the
    # external wall oracle needs the new length, never the saved section.
    oracle_input = dict(design["law"]["section"], height_mm=h + 1)
    return audit_route(occt, oracle_input, new, work / "native.step", ideal)


def replay(cli, occt, editor, root, retained):
    overrides = []
    fixed_grid.control()
    sources, edits = root / "initial", root / "edited"
    sources.mkdir()
    for index, (key, value) in enumerate(inputs(False)):
        work = sources / str(index)
        work.mkdir()
        print(key, flush=True)
        probe(cli, occt, work, value)
    subprocess.run([editor, sources, edits], check=True, timeout=900)
    assert {d.name for d in edits.iterdir()} == {
        d.name for d in sources.iterdir() if (d / "body.step").exists()
    }
    accepted = 0
    counts = Counter()
    denied = []
    for d in sorted(edits.iterdir()):
        source = sources / d.name
        original = load(source / "feature.json")
        design = load(source / "definition.json")
        assert (
            design == original["section"]["base"]
            and design["law"]["kind"] == "extrusion"
        )
        design["law"]["length"] += 1
        if (d / "refusal").exists():
            denied.append(old_grid(original, design, d, cli))
        else:
            if retained and "retained_axial_spans" in load(d / "native.json")["section"]["base"]:
                overrides.append(old_grid(original, design, d, cli, True))
                design["retained_axial_spans"] = overrides[-1][0]
            counts.update(successful(original, design, d, source, occt))
            accepted += 1
    comparisons = [(2, 3, 46), (6, 10, 96)]
    if retained:
        assert accepted == 10 and not denied and sorted(overrides) == comparisons
        assert counts == {"line": 49, "nurbs": 72}, counts
    else:
        # The old run and its counts belong to the historical control only.
        assert accepted == 8 and sorted(denied) == comparisons, (accepted, denied)
        assert counts == {"line": 49, "nurbs": 42}, counts
    print(
        "Accepted and reopened",
        accepted,
        "atomic refusals",
        len(denied),
        "edited wall pieces",
        dict(counts),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cli", "occt", "editor"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--retained", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        replay(
            args.cli.resolve(), args.occt.resolve(), args.editor.resolve(), Path(work), args.retained
        )
