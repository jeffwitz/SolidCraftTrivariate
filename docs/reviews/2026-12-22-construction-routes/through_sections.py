"""Read both native through-section representations without switching constructors.

Offline engineering check, not an admission predicate, sample or cost study.
"""

import argparse
from collections import Counter
from copy import deepcopy
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.interpolate import BSpline

from probes import inputs
from wall_oracle import check_walls


def moments(c):
    # Green integrals of (area, int x dA, int y dA), computed from the
    # authored curves only. No tessellation, kernel partition or face normals.
    gl, weights = np.polynomial.legendre.leggauss(40)
    t = (gl + 1) / 2
    rows = np.zeros(3)

    def add(x, y, dx, dy, k):
        rows[:] += (
            k
            / 4
            * np.array(
                [
                    (x * dy - y * dx) @ weights,
                    (x * x * dy) @ weights,
                    (-y * y * dx) @ weights,
                ]
            )
        )

    if "vertices" in c:
        vv = np.array(c["vertices"], dtype=float)
        for p, q in zip(vv, np.roll(vv, -1, axis=0)):
            x, y = p[:, None] + (q - p)[:, None] * t
            add(x, y, *(q - p), 1)
    else:
        for e in c["nurbs_entities"]:
            curve = BSpline(e["knots"], e["controls"], e["degree"], extrapolate=False)
            for a, b in zip(curve.t, curve.t[1:]):
                if a == b:
                    continue
                u = a + (b - a) * t
                X, Y, w = curve(u).T
                dX, dY, dw = curve(u, nu=1).T
                x = X / w
                y = Y / w
                add(x, y, (dX - x * dw) / w, (dY - y * dw) / w, b - a)
    return rows * np.sign(rows[0])


def reference(r):
    area, mx, my = moments(r["outer"]) - sum(moments(loop) for loop in r["operations"])
    h = r["height_mm"]
    assert area > 0 and all(
        loop["operation"] == "remove" and loop["z_interval_mm"] == [0, h]
        for loop in r["operations"]
    )
    return np.array([area * h, mx / area, my / area, h / 2])


def run(cli, cmd, source, output=None, negative=False):
    args = [cli, cmd, source]
    sentinel = b"pre-existing geometry\n"
    if output:
        output.write_bytes(sentinel)
        args.append(output)
    process = subprocess.run(args, capture_output=True, timeout=420, check=False)
    reply = json.loads(process.stdout)
    if negative:
        assert process.returncode == 1 and reply["status"] == "error", reply
        assert output.read_bytes() == sentinel, cmd
        print(f"  {cmd}: refused atomically: {reply['reason']}")
    else:
        assert process.returncode == 0, (cmd, reply, process.stderr)
        assert not output or output.read_bytes() not in (b"", sentinel)
    return reply


def corruptions(model):
    # Deliberately break provenance in memory, never publish these objects.
    edited = deepcopy(model)
    body = edited.get("body", edited)
    faces = body.get("boundary_regions", body.get("design_faces"))
    side = next(
        f
        for f in faces
        if "sketch_entity_id" in f["lineage"].get("source", f["lineage"])
    )
    src = side["lineage"].get("source", side["lineage"])
    old = src["sketch_entity_id"]
    src["sketch_entity_id"] = None
    yield edited
    src["sketch_entity_id"] = old
    for face in faces:
        domain = face.get("metadata", face).get("source_domain")
        if domain:
            domain["oriented_subinterval"].reverse()
            yield edited
            domain["oriented_subinterval"].reverse()
            break
    faces.append(side)
    yield edited


def audit_route(occt, recipe, model, step, expected):
    # The OCCT subprocess does no repair. It checks a single valid solid and
    # shell before integrating volume and first moments from the STEP alone.
    out = subprocess.check_output([occt, step], timeout=180)
    values = np.array([float(x) for x in out.splitlines()[-1].split()])
    assert values.shape == (4,) and np.all(np.isfinite(values))
    # Same test criterion as tests/references/stations/oracle.rs::close.
    assert np.all(abs(values - expected) <= 2e-7 * np.maximum(1, abs(expected))), (
        values,
        expected,
    )
    counts = check_walls(recipe, model)
    for damaged in corruptions(model):
        try:
            check_walls(recipe, damaged)
        except AssertionError:
            continue
        raise AssertionError("wall oracle accepted a provenance mutation")
    return counts


def probe(cli, occt, work, design):
    # Keep every number literal in the section sent to the block constructor.
    definition = json.loads(design, parse_float=Q)
    raw = design.partition('"section":')[2]
    _, end = json.JSONDecoder().raw_decode(raw)
    recipe = json.loads(raw[:end], parse_float=Q)
    assert recipe == definition["law"]["section"]
    section, station, blocks, native, step = [
        work / name
        for name in (
            "section.json",
            "definition.json",
            "blocks.json",
            "feature.json",
            "body.step",
        )
    ]
    section.write_text(raw[:end])
    station.write_text(design)
    negative = any(
        op["z_interval_mm"] != [0, recipe["height_mm"]] for op in recipe["operations"]
    )
    run(cli, "build", section, blocks, negative)
    report = run(cli, "compile-station-solid", station, native, negative)
    if negative:
        return None
    cert = report["certificate"]
    assert [
        cert[x] for x in ("geometry", "map", "condition", "limit", "method", "analysis")
    ] == [
        "single_coverage",
        "positive_closed_spans",
        "certified",
        50,
        "exact",
        "deferred",
    ]
    # Only numerical moments use binary floating point. Trace comparisons
    # below use the rational values obtained directly from the input text.
    expected = reference(json.loads(section.read_bytes()))
    assert run(cli, "audit", blocks)["status"] == "valid"
    run(cli, "export-step", blocks, step)
    first = audit_route(
        occt, recipe, json.loads(blocks.read_bytes(), parse_float=Q), step, expected
    )
    saved = json.loads(native.read_bytes(), parse_float=Q)
    assert saved["section"]["base"] == definition
    replay = run(cli, "audit-native-feature", native, step)
    assert (
        replay["definition_reproduces_body"] is True
        and replay["revision"] == report["revision"]
    )
    second = audit_route(occt, recipe, saved, step, expected)
    return first, second


def main():
    if not __debug__:
        raise RuntimeError("run with Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cli", type=Path)
    parser.add_argument("occt", type=Path)
    args = parser.parse_args()
    accepted = refused = 0
    blocks = Counter()
    stations = Counter()
    for name, design in inputs(False):
        print(name, flush=True)
        with TemporaryDirectory() as work:
            result = probe(args.cli.resolve(), args.occt.resolve(), Path(work), design)
        if result is None:
            refused += 1
        else:
            accepted += 1
            blocks.update(result[0])
            stations.update(result[1])
    assert (accepted, refused) == (10, 1), (accepted, refused)
    print(f"{accepted} through sections, {refused} blind refusal on both paths")
    print("Wall pieces (not design entity counts):", dict(blocks), dict(stations))


if __name__ == "__main__":
    main()
