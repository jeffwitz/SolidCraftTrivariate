"""Frozen field, two integration domains. See mixed-matched-five-protocol.md."""

import argparse
import gzip
import json
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from time import monotonic

import numpy as np

from compare_mixed_fem import ROOT, check_map, diff, reference, save, traces
from matched_five import inputs, mech
from mixed_fem_points import owners
from mixed_fem_tensor import von_mises
from mixed_sections import read


def measure(name, fem, out, p5, model, mat, xyz):
    row = json.loads((out / f"{name}.json").read_text())
    path = out / f"{name}.json.gz"
    row["solution_sha256"] = sha256(path.read_bytes()).hexdigest()
    with gzip.open(path, "rt") as fp:
        solution = json.load(fp)
    quadrature_keys = (
        ("order", "samples")
        if "order" in solution
        else ("quadrature", "section_stations")
    )
    for k in ("free_dofs", *quadrature_keys, "strain_energy_n_mm", "applied_force_n"):
        if solution[k] != row[k]:
            raise ValueError(f"{name} metadata mismatch for {k}")
    start = monotonic()
    field = mech.evaluator(solution)

    def evaluate(points, ix, src):
        # The C1 physical field has one gradient even at a shared face.
        return np.concatenate(
            [field(points[k : k + 12000], mat)[1] for k in range(0, len(points), 12000)]
        )

    x = xyz.reshape(-1, 3)
    ix, src = owners(model, x)
    if xyz.shape != (2, 2, 2224, 3) or len(np.unique(ix)) != len(x):
        raise ValueError("uncovered profiles")
    sigma = evaluate(x, ix, src).reshape(*xyz.shape[:-1], 3, 3)
    if not np.isfinite(sigma).all():
        raise ValueError("nonfinite stress")
    vm = von_mises(sigma)
    lines = traces(
        xyz,
        vm,
        np.load(fem / "P5-probes.npy"),
        sigma,
        np.load(out / "tensor.npz")["sigma"],
    )
    maps, arrays = zip(
        *(check_map(evaluate, model, fem, i) for i in range(2)), strict=True
    )
    for i, (r, a) in enumerate(zip(maps, arrays, strict=True)):
        with np.load(fem / f"P5-cut{i}.npz") as d:
            left = d["x"] < 10
            r["y_mm"] = float(d["y"])
            r["left_right_mpa"] = [np.nanmax(a[:, mask]) for mask in (left, ~left)]
    bias = row["strain_energy_n_mm"] / p5["energy"] - 1
    volume = row["volume_mm3"] / p5["volume"] - 1
    area = row["area_mm2"] / p5["area"] - 1
    tests = dict(
        energy=abs(bias) <= 0.01,
        geometry=max(abs(area), abs(volume)) <= 0.001,
        equilibrium=max(row["relative_residual"], row["imbalance"]) < 1e-8,
        profiles=all(p["passed"] for p in lines),
        rasters=all(p["passed"] for p in maps),
    )
    row.update(
        sampling_s=monotonic() - start,
        profiles=lines,
        rasters=maps,
        energy_bias=bias,
        area_bias=area,
        volume_bias=volume,
        checks=tests,
        passed=all(tests.values()),
    )
    np.savez_compressed(out / (name + ".npz"), vm=vm, maps=arrays, sigma=sigma)
    return row


def compare(out, fields, xyz, name, baseline):
    with np.load(out / f"{name}.npz") as a, np.load(out / f"{baseline}.npz") as b:
        profiles = traces(xyz, a["vm"], b["vm"], a["sigma"], b["sigma"])
        # The FEM peak and location gates apply only against P5.
        for r in profiles:
            r["passed"] = bool(r["vm_l2"] < 0.02)
        rasters = []
        for x, y in zip(a["maps"], b["maps"], strict=True):
            valid = np.isfinite(y)
            if not np.array_equal(valid, np.isfinite(x)):
                raise ValueError("different raster masks")
            rasters.append(
                dict(
                    vm_l2=diff(x[valid], y[valid]),
                    max_abs_mpa=np.max(abs(x[valid] - y[valid])),
                )
            )
    energy = abs(
        fields[name]["strain_energy_n_mm"] / fields[baseline]["strain_energy_n_mm"] - 1
    )
    return dict(
        field=name,
        baseline=baseline,
        profiles=profiles,
        rasters=rasters,
        energy_change=energy,
        passed=energy < 0.002 and all(r["passed"] for r in profiles),
    )


def run(fem, out):
    base = reference(fem, out)
    report = dict(
        reference=base,
        revision=subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
        ).strip(),
        python=sys.version.split()[0],
        tensor_sha256=sha256((out / "tensor.npz").read_bytes()).hexdigest(),
    )
    job = inputs()[2]
    with (out / "sections.txt").open() as fp:
        model = read(fp)
    xyz = np.load(fem / "probes.npz")["xyz"]
    fields = report["fields"] = {}
    base_space = json.loads((out / "space.json").read_text())
    for name in ("earlier16", "mixed16", "earlier10", "mixed10"):
        print(name, flush=True)
        row = measure(name, fem, out, base["levels"]["P5"], model, job["material"], xyz)
        if any(row["space"][k] != v for k, v in base_space.items()):
            raise ValueError("comparison requires identical spaces")
        fields[name] = row
    quad = report["quadrature"] = {
        d: compare(out, fields, xyz, d + "10", d + "16") for d in ("earlier", "mixed")
    }
    transfer = report["transfer"] = compare(out, fields, xyz, "mixed16", "earlier16")
    report["passed"] = transfer["passed"] and all(
        fields[d + "16"]["passed"] and q["passed"] for d, q in quad.items()
    )
    save(report, out / "metrics.json")
    print("Transfer passed:", report["passed"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fem", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    run(args.fem.resolve(), args.out.resolve())
