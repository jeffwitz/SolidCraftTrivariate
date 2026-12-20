"""Recalculate every comparison from archived, unshifted stress tensors."""

from pathlib import Path
import sys
import json
import numpy as np
from travel import RESULTS, target, checked
from readout import controls, describe, vm, errors
from compare import data, invariant


def relative(x, y):
    if x.shape != y.shape or not np.isfinite(x).all() or not np.linalg.norm(y) > 0:
        raise ValueError("incompatible tensors")
    return float(np.linalg.norm(x - y) / np.linalg.norm(y))


def metrics(x, y):
    return dict(tensor=relative(x, y), vm=relative(vm(x), vm(y)))


def check_run(a, load, reference):
    trace = a["trace"]["selected"]
    err = (
        abs(a["force"][2] / a["area"] + 1)
        if load == "P"
        else trace["max_about_d"] / abs(target()["d"])
    )
    return dict(
        equilibrium=max(a[k] for k in ("residual", "imbalance", "work_error")) < 1.0e-8,
        boundary=err < 1.0e-8
        and (
            a["imposed"] == 0
            if load == "P"
            else a["force"] == [0, 0, 0]
            and a["target_mm"] == target()["d"]
            and trace["tangent_max"] > 0
            and a["imposed"] == reference["imposed"]
        ),
        budget=a["peak_KiB"] <= 15 * 1024**2 and a["free"] <= reference["free"],
        geometry=max(abs(a[k] / reference[k] - 1) for k in ("volume", "area")) < 1.0e-4
        and a["sample_det"] > 0,
        affine=a["affine_max"] < 1.0e-8,
    )


def response(a, load):
    return a["energy"] if load == "P" else abs(a["reaction"][2])


def local(terms, coarse, fine):
    spread = metrics(coarse, fine)
    results = {name: metrics(a, fine) for name, a in terms.items()}
    outcome = {}
    for key in ("W", "M", "R"):
        row = results[key]
        ok = max(row.values()) <= 0.10 and all(
            row[k] <= results["H"][k] + 0.02 for k in row
        )
        outcome[key] = (
            "unresolved" if spread["tensor"] > 0.05 else ("pass" if ok else "fail")
        )
    return dict(spread=spread, relative_to_fine=results, gate=outcome)


def score_load(root, load, stations, ref, jumps):
    near = {}
    far = {}
    runs = {}
    overall = {}
    orig = RESULTS / "recipe-dirichlet"
    old = controls()
    if load == "P":
        far_ref = old["P5"]
        y = data(RESULTS / "opening-bevel-fit/metrics.json")["fem"][-1]["energy"]
    else:
        far_ref = np.load(
            checked(
                "dirichlet-crossing/stresses.npz",
                "2f1269454ad49ad3a9c14e83268a68186b41271944694c8fb0846dcfb0248f01",
            )
        )["Uref"]
        y = abs(target()["reaction"])
    base = data(orig / (load + "4.json"))
    near["H"] = stations[load]
    far["H"] = stations[load + "far"]
    runs["H"] = base
    graded = []
    for idx in ("G0", "G1"):
        f = np.load(root / (idx + load + ".npz"))
        np.testing.assert_array_equal(f["xyz"], stations["xyz"])
        graded.append(f["near"])
    checks = {}
    for mode in "WMR":
        for q in (9, 6):
            tag = mode + load + str(q)
            key = mode if q == 9 else mode + "6"
            run = data(root / (tag + ".json"))
            runs[key] = run
            a = np.load(root / (tag + "-stress.npz"))
            near[key] = a["near"]
            far[key] = a["far"]
            checks[tag] = check_run(run, load, base)
    if any(runs["W" + q]["free"] != runs["M" + q]["free"] for q in ("", "6")):
        raise ValueError("unequal W/M counts")
    for mode in "HWMR":
        tag = mode + load + ("" if mode == "H" else "9")
        r = runs[mode]
        value = response(r, load)
        profile = describe(far[mode], old["xyz"], far_ref)
        change = errors(invariant(far[mode]), invariant(far["H"]))
        jump = jumps[tag]
        legs = [
            row
            for label, row in jump.items()
            if label == "H-leg" or label.endswith("-H")
        ]
        contact = sum(row["area"] for row in legs)
        rms = np.sqrt(sum(row["area"] * row["rms_mpa"] ** 2 for row in legs) / contact)
        gap = max(d["max_gap_mm"] for d in jump.values())
        overall[mode] = dict(
            response=value,
            free=r["free"],
            reference=y,
            difference=abs(value / y - 1),
            to_H=abs(value / response(base, load) - 1),
            vm=profile["vm"],
            vm_to_H=change.tolist(),
            contact_rms=rms,
            contact_area=contact,
            gap=gap,
        )
        if mode != "H":
            delta = abs(response(runs[mode + "6"], load) / value - 1)
            overall[mode]["order_delta"] = delta
            checks[tag].update(
                global_response=abs(value / y - 1) < 0.01,
                far=max(map(max, profile["vm"])) < 0.03,
                order=delta < 0.001,
                trace=gap < 1.0e-8 and jumps[mode + "-random-max-gap"] < 1.0e-8,
                interface=abs(contact / overall["H"]["contact_area"] - 1) < 1.0e-8,
            )
    groups = {}
    for name, mask in [
        ("straight", ~stations["tapered"]),
        ("tapered", stations["tapered"]),
    ]:
        terms = {k: near[k][mask] for k in "HWMR"}
        delta = {k: metrics(near[k + "6"][mask], terms[k]) for k in "WMR"}
        for k, r in delta.items():
            checks[k + load + "9"]["order_" + name] = r["tensor"] < 0.01
        to_hex = {k: metrics(terms[k], terms["H"]) for k in "WMR"}
        groups[name] = dict(
            count=int(mask.sum() * terms["H"].shape[1]),
            original=local(terms, ref[load + "4"][mask], ref[load + "5"][mask]),
            graded=local(terms, graded[0][mask], graded[1][mask]),
            to_H=to_hex,
            R_closer_to_H=to_hex["R"]["tensor"] < to_hex["W"]["tensor"],
            M_to_W=metrics(terms["M"], terms["W"]),
            order=delta,
        )
    return dict(overall=overall, checks=checks, groups=groups)


def score(root):
    h = np.load(root / "sites.npz")
    ref = np.load(root / "fem.npz")
    np.testing.assert_array_equal(h["xyz"], ref["xyz"])
    jumps = data(root / "jumps.json") | data(root / "split-jumps.json")
    return {load: score_load(root, load, h, ref, jumps) for load in "PU"}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    report = score(root)
    for load, case in report.items():
        print(
            load,
            "numerical/global/far failures",
            [
                (k, c)
                for k, r in case["checks"].items()
                for c, passed in r.items()
                if not passed
            ],
        )
        for name, group in case["groups"].items():
            print(
                name,
                group["original"]["gate"],
                group["graded"]["gate"],
                group["R_closer_to_H"],
            )
    raw = (
        json.dumps(report, indent=2, allow_nan=False, default=lambda v: v.item()) + "\n"
    )
    if sys.argv[2:] == ["--check"]:
        if not (root / "scores.json").read_text() == raw:
            raise ValueError("different score file")
    else:
        (root / "scores.json").write_text(raw)
