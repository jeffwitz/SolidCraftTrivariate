"""Reproduce the divider comparison using the archived typed operations."""

import argparse
import hashlib
import json
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
from time import perf_counter
import zipfile

import numpy as np
from mixed_moments import ARCHIVE, check, diff, relative, support
from mixed_physical import extract, grids, integrate, mech, probes, read, solve


def arm(path, local, cancel):
    with zipfile.ZipFile(ARCHIVE) as z:
        job = json.loads(z.read("job.json"))
    start = perf_counter()
    with path.open() as f:
        m = read(f)
    grid = grids(m, 9, local)
    q = integrate(m, grid, cancel=cancel)
    elapsed = perf_counter() - start
    s = solve(grid, q, job)
    stats = dict(
        q[2],
        integration_s=elapsed,
        wall_s=perf_counter() - start,
        peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        free=s["free_dofs"],
        energy=s["strain_energy_n_mm"],
        residual=check(s["relative_residual"], 1e-8),
        imbalance=check(
            relative(s["applied_force_n"], -np.array(s["reaction_force_n"])), 1e-8
        ),
    )
    return dict(stats=stats, field=s)


def pair(path, local, xyz, job):
    with path.open() as f:
        model = read(f)
    grid = grids(model, 9, local)
    result = {}
    for cancel in (False, True):
        args = [sys.executable, __file__, "--arm", str(path)]
        if local:
            args.append("--local")
        if cancel:
            args.append("--cancel")
        x = json.loads(subprocess.check_output(args))
        s = x["field"]
        q = integrate(model, grid, cancel=cancel)
        u, t = mech.evaluator(s)(xyz, job["material"])
        sites = support(grid, q)
        if not cancel:
            result["original"] = x["stats"]
            orig, ref, values, stress, pattern = q, s, u, t, sites
            continue
        result["compact"] = x["stats"]
        for left, right in zip(pattern, sites, strict=True):
            np.testing.assert_array_equal(left, right)
        assert s["free_dofs"] == ref["free_dofs"]
        assert q[2]["certified_full"] >= orig[2]["certified_full"]
        result["station_change"] = (
            q[2]["section_stations"] - orig[2]["section_stations"]
        )
        result["differences"] = dict(
            diff(orig, q, grid),
            no_shortcut=diff(q, integrate(model, grid, False, cancel=True), grid),
            coefficients=check(
                relative(ref["coefficients"], np.array(s["coefficients"])), 1e-8
            ),
            displacement=check(relative(values, u), 1e-8),
            stress=check(relative(stress, t), 1e-8),
            probes=len(xyz),
            energy=check(
                relative(ref["strain_energy_n_mm"], s["strain_energy_n_mm"]), 1e-8
            ),
        )
    return result


def compare(kernel, folder):
    with zipfile.ZipFile(ARCHIVE) as z:
        job = json.loads(z.read("job.json"))
        doc = json.loads(z.read("feature.json"))
    doc.pop("body", None)
    output = dict(archive_sha256=hashlib.sha256(ARCHIVE.read_bytes()).hexdigest())
    for name in ("rounded", "plain"):
        src = folder / "input.json"
        src.write_text(json.dumps(doc))
        path = folder / "sections"
        start = perf_counter()
        with path.open("w") as stream:
            subprocess.run([kernel, src, "--partial"], check=True, stdout=stream)
        case = dict(replay_s=perf_counter() - start)
        xyz = probes(extract(kernel, src, "direct"))
        for label in ("uniform", "local"):
            case[label] = pair(path, label == "local", xyz, job)
            assert case[label]["station_change"] <= (-1 if name == "rounded" else 0)
        output[name] = case
        doc["edits"].pop()
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--kernel", type=Path)
    p.add_argument("--arm", type=Path)
    p.add_argument("--local", action="store_true")
    p.add_argument("--cancel", action="store_true")
    a = p.parse_args()
    if a.arm:
        print(json.dumps(arm(a.arm, a.local, a.cancel), allow_nan=False))
    else:
        with tempfile.TemporaryDirectory() as folder:
            print(
                json.dumps(compare(a.kernel, Path(folder)), indent=2, allow_nan=False)
            )
