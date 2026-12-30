#!/usr/bin/env python3
"""Replay the three placements in docs/results/turned-section-work/protocol.md."""

import argparse
import json
import math
import sys
from pathlib import Path

from ledger import HERE, TET, guard, read, rows, sha, validate
from records import dump
from run_all import compare, tetra_records

PLANE = HERE.parents[1] / "tests/regressions/plane_partition"
sys.path.insert(0, str(PLANE))
from drawing import export, transform  # noqa: E402

ANGLES = (0, 17, 31.25)
FILE = PLANE / "flange_eight_holes.json"


def model(name):
    return dict(
        name=name,
        history=name,
        young=210000.0,
        poisson=0.3,
        sets=dict(BASE=["F2:start"], TOP=["F4:top"]),
        points=[],
        steps=[
            dict(
                name="Compression",
                supports=[dict(set="BASE", values=[0, 0, 0])],
                loads=[dict(set="TOP", pressure=1.0)],
            )
        ],
        iga=[dict(spacing=float(x), resolve="native_uniform") for x in (30, 20, 12, 8)]
        + [dict(spacing=30.0, resolve="native_edges")],
        tet=[10.0, 7.0, 5.0],
    )


def create(opts, path, angle):
    name = path.stem
    data = model(name)
    dest = opts.drawings / name
    volume = export(name, dest, transform(read(FILE), angle))
    dump(
        dest / "checks.json",
        dict(
            sha256=sha(dest / f"{name}.sc"),
            volume_mm3=volume,
            input_sha256=sha(FILE),
            angle=angle,
        ),
    )
    dump(path, data)


def checked_force(row, area):
    for key, sign in [("force", -1), ("reaction", 1)]:
        expected = [0.0, 0.0, sign * area]
        if not math.dist(row[key], expected) <= area * 1.0e-6:
            raise ValueError(f"{key} does not match the independent area")


def read_run(opts, path, angle):
    src = opts.drawings / path.stem
    root = opts.out / path.stem
    case = read(path)
    entry = read(src / "checks.json")
    if (
        case != model(path.stem)
        or entry["input_sha256"] != sha(FILE)
        or entry["angle"] != angle
        or entry["sha256"] != sha(src / (path.stem + ".sc"))
    ):
        raise ValueError("unverified case or drawing")
    surfaces = read(root / "design/surfaces.json")
    area = surfaces["area"]["TOP"]
    report, *iga = rows(root / "iga/records.jsonl")
    volume = entry["volume_mm3"]
    if not abs(report["volume"] / volume - 1) <= 1e-6 or not area > 0:
        raise ValueError("changed volume or empty load")
    tet = tetra_records(root / "tet", case)
    validate(case, "IGA", iga, volume)
    validate(case, TET, tet, volume)
    for row in iga:
        if "energy" in row:
            if row["solver"] != "parents" or min(row["spans"], row["parents"]) <= 0:
                raise ValueError("different field or invalid partition")
            checked_force(row, area)
    return dict(
        angle=angle,
        host_volume=volume,
        areas=surfaces["area"],
        step=surfaces["sha256"],
        drawing=entry["sha256"],
        records=iga + tet,
    )


def replay(opts):
    opts.out = opts.out.resolve()
    opts.out.mkdir(exist_ok=opts.resume)
    opts.drawings = opts.out / "drawings"
    opts.drawings.mkdir(exist_ok=opts.resume)
    opts.tool = opts.tool.resolve(strict=True)
    opts.material = opts.material.resolve(strict=True)
    opts.stage = "all"
    opts.reserve_gib = 100
    actual = []
    errors = []
    for angle in ANGLES:
        guard(opts.out, opts.reserve_gib)
        path = opts.out / (f"turn_{angle}".replace(".", "_") + ".json")
        try:
            if not opts.resume or not path.exists():
                create(opts, path, angle)
            compare(opts, path)
            actual.append(read_run(opts, path, angle))
        except (ValueError, KeyError, RuntimeError, OSError) as exc:
            errors.append(dict(angle=angle, error=repr(exc)))
        payload = dict(
            tool=sha(opts.tool),
            material=sha(opts.material),
            completed=actual,
            failed=errors,
        )
        (opts.out / "record.json").write_text(
            json.dumps(payload, allow_nan=False, indent=2) + "\n"
        )
    if errors:
        raise SystemExit(errors)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("tool", type=Path)
    p.add_argument("material", type=Path)
    p.add_argument("--resume", action="store_true")
    replay(p.parse_args())
