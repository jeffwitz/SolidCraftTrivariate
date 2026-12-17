"""Fixed two-cut study. See docs/results/mixed-support-fem-protocol.md."""

import argparse
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic
import zipfile

import numpy as np
import scipy
from mixed_fem_points import owners, split_sampler
from mixed_fem_tensor import check_archive, von_mises
from mixed_physical import grids, integrate, mech, read, solve
from mixed_separated import prepare, solve_components

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "docs/results"
LABELS = ["uniform9", "thb9", "uniform15", "thb15"]


def rebuild(kernel, out):
    inputs = {}
    with zipfile.ZipFile(RESULTS / "crossed-localization/inputs.zip") as z:
        for name, digest in [
            (
                "feature.json",
                "64a38bb01fa67c2da6517b81360361959d0a5316b2637506dc2607e2a2af6e81",
            ),
            (
                "job.json",
                "e9de39e88acfbf60987008463b3a9d47f82814e4629ec7d3d9c24bf985954f3f",
            ),
        ]:
            if sha256(z.read(name)).hexdigest() != digest:
                raise ValueError(name)
            inputs[name] = json.loads(z.read(name))
    inputs["feature.json"].pop("body")
    for name, value in inputs.items():
        (out / name).write_text(json.dumps(value))
    durations = {}
    digest = "7be98e34d1b8690d89e377b97a0fbbacc49466c5d50d6930f11617cd111815a8"
    for route in ["partial", "strips"]:
        start = monotonic()
        data = subprocess.check_output([kernel, out / "feature.json", "--" + route])
        durations[route] = monotonic() - start
        if sha256(data).hexdigest() != digest:
            raise ValueError("unexpected " + route + " stream")
    (out / "sections.txt").write_bytes(data)
    return dict(
        seconds=durations,
        stream_sha256=digest,
        kernel_sha256=sha256(kernel.read_bytes()).hexdigest(),
    )


def diff(a, b):
    return np.linalg.norm(a - b) / np.linalg.norm(b)


def peaks(x, a, b):
    i, j = int(a.argmax()), int(b.argmax())
    return dict(
        vm_l2=diff(a, b),
        peak_mpa=a[i],
        position_mm=x[i].tolist(),
        reference_mpa=b[j],
        reference_mm=x[j].tolist(),
        peak_error=abs(a[i] / b[j] - 1),
        motion_mm=np.linalg.norm(x[i] - x[j]),
    )


def traces(xyz, vm, ref, sigma=None, target=None):
    rows = []
    for i, j in np.ndindex(2, 2):
        a, b, x = vm[i, j], ref[i, j], xyz[i, j]
        r = peaks(x, a, b)
        same = (r["position_mm"][0] < 10) == (r["reference_mm"][0] < 10)
        ok = r["vm_l2"] <= 0.05 and r["peak_error"] <= 0.05
        left = x[:, 0] < 10
        r.update(
            y_mm=x[0, 1],
            offset_mm=(j + 1) / 2,
            same_tip=same,
            left_right_mpa=[a[left].max(), a[~left].max()],
        )
        if sigma is None:
            ok = r["vm_l2"] < 0.03 and r["peak_error"] < 0.05 and r["motion_mm"] < 0.75
        else:
            r["tensor_l2"] = diff(sigma[i, j], target[i, j])
            if j == 0:
                ok = ok and same and r["motion_mm"] <= 0.75
        r["passed"] = bool(ok)
        rows.append(r)
    return rows


def raster(model, fem, i):
    data = np.load(fem / f"P5-cut{i}.npz")
    x, z = np.meshgrid(data["x"], data["z"])
    ref = data["f"]
    finite = np.isfinite(ref)
    xyz = np.column_stack([x[finite], np.full(finite.sum(), data["y"]), z[finite]])
    ix, src = owners(model, xyz)
    common, remap = np.unique(ix, return_inverse=True)
    mask = np.zeros_like(finite)
    mask[finite] = np.isin(np.arange(len(xyz)), common)
    return xyz[common], remap, src, ref, mask


def check_map(evaluate, model, fem, i):
    xyz, ix, src, ref, mask = raster(model, fem, i)
    vm = von_mises(evaluate(xyz, ix, src))
    if not np.isfinite(vm).all():
        raise ValueError("nonfinite field")
    result = np.full_like(ref, np.nan)
    result[mask] = vm
    r = peaks(xyz, vm, ref[mask])
    retained = mask.flat[np.nanargmax(ref)]
    r.update(
        common=int(mask.sum()),
        excluded=int(np.isfinite(ref).sum() - mask.sum()),
        fem_peak_retained=bool(retained),
        full_fem_mpa=np.nanmax(ref),
        passed=bool(retained and r["peak_error"] <= 0.1 and r["motion_mm"] <= 0.75),
    )
    return r, result


def field(model, job, name):
    mat = job["material"]
    if name == "published":
        with gzip.open(RESULTS / "physical-thb/result.json.gz", "rt") as fp:
            r = json.load(fp)
        elapsed = 288.39
        r["leaves"] = r["thb_leaf_count"]
    else:
        mode, option = name.split("-")
        t = monotonic()
        grid = grids(model, 9 if mode.endswith("9") else 15, mode.startswith("thb"))
        if option == "split":
            system = prepare(model, grid, cancel=True)
            r, coef = solve_components(system, job)
            elapsed = monotonic() - t
            return r, elapsed, split_sampler(system, coef, mat)
        r = solve(grid, integrate(model, grid, cancel=True), job)
        elapsed = monotonic() - t
    fun = mech.evaluator(r)

    def evaluate(xyz, ix, src):
        return np.concatenate(
            [fun(xyz[k : k + 12000], mat)[1] for k in range(0, len(xyz), 12000)]
        )

    return r, elapsed, evaluate


def measure(name, fem, out):
    job = json.loads((out / "job.json").read_text())
    with (out / "sections.txt").open() as f:
        model = read(f)
    base = json.loads((fem / "P5.json").read_text())
    r, elapsed, evaluate = field(model, job, name)
    row = {
        k: r[k]
        for k in [
            "free_dofs",
            "leaves",
            "material_leaves",
            "fragments",
            "multiple_fragment_leaves",
            "split_columns",
            "additional_scalar_columns",
            "section_stations",
            "extensions",
            "volume_mm3",
            "area_mm2",
            "strain_energy_n_mm",
            "relative_residual",
            "applied_force_n",
            "reaction_force_n",
        ]
        if k in r
    }
    load = np.array(r["applied_force_n"])
    imbalance = np.linalg.norm(load + r["reaction_force_n"]) / np.linalg.norm(load)
    energy = r["strain_energy_n_mm"] / base["energy"] - 1
    if (
        max(
            abs(r["volume_mm3"] / base["volume"] - 1),
            abs(r["area_mm2"] / base["area"] - 1),
        )
        > 0.001
    ):
        raise ValueError("area or volume mismatch")
    start = monotonic()
    xyz = np.load(fem / "probes.npz")["xyz"]
    x = xyz.reshape(-1, 3)
    ix, src = owners(model, x)
    if len(x) != 8896 or len(np.unique(ix)) != len(x):
        raise ValueError("missing profile stations")
    sigma = evaluate(x, ix, src).reshape(xyz.shape[:-1] + (3, 3))
    if not np.isfinite(sigma).all():
        raise ValueError("nonfinite profile")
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
    row.update(
        calculation_s=elapsed,
        sampling_s=monotonic() - start,
        imbalance=imbalance,
        energy_bias=energy,
        profiles=lines,
        rasters=maps,
        equilibrium_passed=bool(max(r["relative_residual"], imbalance) < 1e-8),
        energy_passed=bool(abs(energy) <= 0.01),
    )
    np.savez_compressed(out / (name + ".npz"), vm=vm, maps=arrays)
    return row


def reference(fem, out):
    cwd = Path.cwd()
    try:
        os.chdir(fem)
        check_archive()
    finally:
        os.chdir(cwd)
    data = np.load(out / "tensor.npz")
    xyz = np.load(fem / "probes.npz")["xyz"]
    check = {k: data[k].item() for k in data if k != "sigma"}
    past = {}
    previous = prev_vm = None
    for k in [3, 4, 5]:
        meta = json.loads((fem / f"P{k}.json").read_text())
        vm = np.load(fem / f"P{k}-probes.npy")
        if k > 3:
            delta = abs(previous["energy"] / meta["energy"] - 1)
            meta.update(
                energy_change=delta,
                energy_passed=delta < 0.005,
                profiles=traces(xyz, prev_vm, vm),
            )
        past[f"P{k}"] = meta
        previous, prev_vm = meta, vm
    if not (
        diff(von_mises(data["sigma"]), prev_vm) < 1e-9 and check["inversion_mm"] < 1e-6
    ):
        raise ValueError("FEM tensor mismatch")
    past["P5"]["calculation_s"] = 105.78
    return dict(levels=past, tensor_check=check)


def run(kernel, fem, out):
    report = dict(
        reference=reference(fem, out),
        rebuild=rebuild(kernel, out),
        numpy=np.__version__,
        scipy=scipy.__version__,
        python=sys.version.split()[0],
        revision=subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
        ).strip(),
    )
    modes = report["fields"] = {}
    for name in [f"{g}-{opt}" for g in LABELS for opt in ("shared", "split")] + [
        "published"
    ]:
        print(name, flush=True)
        subprocess.run(
            [sys.executable, __file__, str(fem), str(out), "--mode", name], check=True
        )
        modes[name] = json.loads((out / (name + ".json")).read_text())
    report["improvement"] = {}
    for g in LABELS:
        a, b = (modes[g + "-" + opt] for opt in ["shared", "split"])
        report["improvement"][g] = all("profiles" in r for r in (a, b)) and all(
            b["profiles"][i][k] < a["profiles"][i][k]
            for i in [0, 2]
            for k in ["vm_l2", "tensor_l2"]
        )
    save(report, out / "metrics.json")


def save(data, path):
    path.write_text(
        json.dumps(data, indent=2, allow_nan=False, default=lambda v: v.item()) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fem", type=Path)
    p.add_argument("out", type=Path)
    option = p.add_mutually_exclusive_group(required=True)
    option.add_argument("--kernel", type=Path)
    option.add_argument(
        "--mode",
        choices=[f"{g}-{opt}" for g in LABELS for opt in ("shared", "split")]
        + ["published"],
    )
    a = p.parse_args()
    if a.mode:
        try:
            result = measure(a.mode, a.fem, a.out)
        except ValueError as exc:
            print("REFUSED", exc, flush=True)
            result = dict(refusal=str(exc))
        save(result, a.out / (a.mode + ".json"))
    else:
        os.environ.update(
            SCT_THB_DIRECT="scipy",
            OPENBLAS_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
        )
        run(a.kernel, a.fem, a.out)
