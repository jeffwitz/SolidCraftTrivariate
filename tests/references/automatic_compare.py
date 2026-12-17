"""Known two-cut test. Compare only after the independent solves have finished."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from time import monotonic

import numpy as np

from compare_mixed_fem import ROOT, rebuild, reference, save, RESULTS
from compare_matched_five import measure, compare
from matched_five import digest, mech
from mixed_physical import integrate
from mixed_sections import read

RUNS = {
    "curvature": ("curvature", 65000),
    "pilot": ("pilot", 65000),
    "wider": ("curvature", 80000),
    "graded": ("graded", 65000),
    "gradedWide": ("graded", 80000),
}


def model(out):
    with (out / "sections.txt").open() as fp:
        return read(fp)


def store(out, name, field):
    # Section quadrature counts stations, not 3D sample points.
    with gzip.GzipFile(out / f"{name}.json.gz", "wb", mtime=0) as f:
        f.write(json.dumps(field, allow_nan=False).encode())
    row = {k: v for k, v in field.items() if k not in ("thb", "coefficients", "frame")}
    row["imbalance"] = np.linalg.norm(
        np.add(field["applied_force_n"], field["reaction_force_n"])
    ) / np.linalg.norm(field["applied_force_n"])
    row["calculation_s"] = field["seconds"]
    row["masks_sha256"] = sha256(
        json.dumps(
            [field[k] for k in ("frame", "thb_splits", "thb")], sort_keys=True
        ).encode()
    ).hexdigest()
    save(row, out / f"{name}.json")


def solve(out, bin_dir, name):
    method, budget = RUNS[name]
    target = out / f"{name}.raw"
    command = [
        sys.executable,
        str(ROOT / "scripts/experiments/mixed_physical.py"),
        str(out / "feature.json"),
        str(out / "job.json"),
        "--kernel",
        str(bin_dir / "mixed_moments"),
        "--grid-kernel",
        str(bin_dir / "physical-grid-cells"),
        "--route",
        "strips",
        "--cancel-dividers",
        "--auto-thb",
        method,
        "--max-dofs",
        str(budget),
        "--count",
        "21",
        "--depth",
        "6" if method == "graded" else "5",
        "--output",
        str(target),
    ]
    start = monotonic()
    subprocess.run(command, check=True)
    wall = monotonic() - start
    field = json.loads(target.read_text())
    field["wall_s"] = wall
    store(out, name, field)
    target.unlink()


def replay(out, bin_dir, name):
    with gzip.open(out / (name + ".json.gz")) as fp:
        sol = json.load(fp)
    grid = mech.layout(sol)
    f, masks, lay = grid
    trans, sites = mech.transform(*grid)
    job = json.loads((out / "job.json").read_text())
    for q in (23, 27):
        t = monotonic()
        M, F, stats = integrate(model(out), grid, shortcut=False, cancel=True, order=q)
        ratio, load = mech.support(f, M, F, trans, lay["scales"])
        ext = mech.constraints(sites, ratio, load, sol["threshold"]).tocsr()
        ext.sum_duplicates()
        ext.sort_indices()
        sig = digest(ext.data, ext.indices, ext.indptr)
        if q == 23:
            a = json.loads((out / f"{name}.json").read_text())
            if ext.shape[1] * 3 != a["free_dofs"]:
                raise ValueError("basis size changed")
            a["extension_sha256"] = sig
            save(a, out / f"{name}.json")
            continue
        check = mech.compute(
            *grid,
            job,
            M,
            F,
            stats["section_stations"],
            q,
            sol["threshold"],
            t,
            fixed_extension=ext,
            kernel=bin_dir / "physical-grid-cells",
        )
        for key in ("samples", "order", "load_order"):
            check.pop(key)
        check.update(stats, extension_sha256=sig, quadrature="mixed section check q27")
        store(out, name + "27", check)


def assess(fem, out):
    base = json.loads((RESULTS / "mixed-matched-five/metrics.json").read_text())[
        "fields"
    ]["earlier16"]
    ref = reference(fem, out)
    mat = json.loads((out / "job.json").read_text())["material"]
    m = model(out)
    xyz = np.load(fem / "probes.npz")["xyz"]
    fields = {}
    scores = {}
    for name in RUNS:
        check = name + "27"
        for k in [name, check]:
            fields[k] = measure(k, fem, out, ref["levels"]["P5"], m, mat, xyz)
        a, b = fields[name], fields[check]
        q = compare(out, fields, xyz, check, name)
        same = all(
            a[k] == b[k] for k in ("masks_sha256", "extension_sha256", "free_dofs")
        )
        eligible = bool(
            a["passed"] and same and q["passed"] and a["free_dofs"] <= base["free_dofs"]
        )
        p = a["profiles"][::2]
        before = base["profiles"][::2]
        accuracy = all(
            i["vm_l2"] < j["vm_l2"] and i["motion_mm"] == 0
            for i, j in zip(p, before, strict=True)
        ) and max(i["peak_error"] for i in p) <= max(j["peak_error"] for j in before)
        efficient = all(
            i["vm_l2"] < 0.01
            and i["peak_error"] < 0.01
            and i["tensor_l2"] < 0.02
            and i["motion_mm"] <= 0.1
            for i in p
        ) and all(a[k] <= 0.9 * base[k] for k in ("calculation_s", "free_dofs"))
        scores[name] = dict(
            same_basis=same,
            quadrature=q,
            eligible=eligible,
            accuracy=eligible and accuracy,
            efficiency=eligible and efficient,
        )
        print(
            name,
            a["checks"],
            a["free_dofs"],
            a["calculation_s"],
            [i["vm_l2"] for i in p],
            same,
            q["passed"],
            accuracy,
            efficient,
            flush=True,
        )
    save(
        dict(
            reference=ref,
            fields=fields,
            scores=scores,
            preparation=json.loads((out / "preparation.json").read_text()),
            revision=subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
            ).strip(),
        ),
        out / "metrics.json",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("bin", type=Path)
    p.add_argument("phase", choices=["build", "solve", "replay", "score"])
    p.add_argument("--case", choices=RUNS)
    p.add_argument("--fem", type=Path)
    a = p.parse_args()
    if a.phase == "build":
        data = rebuild(a.bin / "mixed_moments", a.out)
        data["helper_sha256"] = sha256(
            (a.bin / "physical-grid-cells").read_bytes()
        ).hexdigest()
        save(data, a.out / "preparation.json")
    elif a.phase == "score":
        assess(a.fem, a.out)
    else:
        for name in [a.case] if a.case else RUNS:
            print(a.phase, name, flush=True)
            (solve if a.phase == "solve" else replay)(a.out, a.bin, name)
