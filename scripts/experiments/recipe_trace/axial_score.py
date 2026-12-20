"""Frozen comparisons. Lower stress differences on unresolved sites are not wins."""

from pathlib import Path
import sys
import json
import numpy as np
from travel import target, checked, RESULTS
from readout import describe, vm, controls
from rim_score import response, relative, metrics


NAMES = ("H0", "Hb", "H1", "A0", "Ab", "A1")


def data(path):
    return json.loads(path.read_text())


def check(a, load, geo):
    p = load == "P"
    f = np.array(a["force"])
    return dict(
        stationarity=max(
            a[k]
            for k in ("residual", "imbalance", "work_error", "affine_max", "bottom")
        )
        < 1e-8,
        boundary=(
            bool(np.linalg.norm(f + [0, 0, a["area"]]) / a["area"] < 1e-8)
            and a["imposed"] == 0
            if p
            else a["imposed"] == 1318
            and a["force"] == [0, 0, 0]
            and a["travel_error"] < 1e-8
            and a["tangent"] > 0
        ),
        geometry=a["sample_det"] > 0
        and max(abs(a[k] / geo[k] - 1) for k in ("area", "volume")) < 1e-4,
        memory=a["peak_KiB"] <= 15 * 1024**2,
    )


def compare(x, y, u, v, pts):
    a, b = vm(x), vm(y)
    i, j = int(a.argmax()), int(b.argmax())
    return dict(
        **metrics(x, y),
        displacement=relative(u, v),
        peak_mpa=a[i],
        fem_peak_mpa=b[j],
        shift_mm=np.linalg.norm(pts[i] - pts[j]),
        peak_xyz=pts[i].tolist(),
        fem_peak_xyz=pts[j].tolist(),
    )


def grade(spread, row, control):
    if spread["tensor"] > 0.05:
        return "unresolved"
    return (
        "pass"
        if all(row[k] <= 0.1 and row[k] <= control[k] + 0.02 for k in ("tensor", "vm"))
        else "fail"
    )


def group(mask, near, sol, ref, load, x):
    pts = x[mask]
    y = ref[load + "5"][mask]
    v = ref[load + "5u"][mask]
    spread = compare(ref[load + "4"][mask], y, ref[load + "4u"][mask], v, pts)
    results = {
        name: compare(near[name][mask], y, sol[name][mask], v, pts) for name in NAMES
    }
    for name in NAMES:
        row = results[name]
        row["gate"] = grade(spread, row, results[name[0] + "0"])
        row["order"] = metrics(near[name + "4"][mask], near[name][mask])
        row["order_pass"] = row["order"]["tensor"] < 0.01
    return dict(count=int(mask.sum()), spread=spread, variants=results)


def score_load(folder, load, sites, ref):
    old = controls()
    xyz = sites["xyz"]
    np.testing.assert_array_equal(xyz, ref["xyz"])
    geo = data(RESULTS / "recipe-dirichlet/P4.json")
    if load == "P":
        y = data(RESULTS / "opening-bevel-fit/metrics.json")["fem"][-1]["energy"]
        far = old["P5"]
    else:
        y = abs(target()["reaction"])
        far = np.load(
            checked(
                "dirichlet-crossing/stresses.npz",
                "2f1269454ad49ad3a9c14e83268a68186b41271944694c8fb0846dcfb0248f01",
            )
        )["Uref"]
    rim = np.load(RESULTS / "mixed-bezier/fem.npz")
    tapered = np.load(RESULTS / "mixed-bezier/sites.npz")["tapered"]
    near = {}
    sol = {}
    summary = {}
    checks = {}
    numbers = {}
    runs = {}
    for name in NAMES:
        for q in (4, 6):
            tag = name + load + str(q)
            key = name if q == 6 else name + "4"
            run = data(folder / (tag + ".json"))
            a = np.load(folder / (tag + "-stress.npz"))
            np.testing.assert_array_equal(xyz, a["xyz"])
            near[key] = a["near"]
            sol[key] = a["u"]
            checks[tag] = check(run, load, geo)
            numbers[key] = response(run, load)
            runs[key] = run
        opening = describe(a["opening"], old["xyz"], far)
        stats = {}
        for label, mask in [("straight", ~tapered), ("tapered", tapered)]:
            stats[label] = metrics(a["rim"][mask], rim[load + "5"][mask])
            stats[label]["spread"] = metrics(
                rim[load + "4"][mask], rim[load + "5"][mask]
            )
        value = numbers[name]
        delta = abs(numbers[name + "4"] / value - 1)
        gap = abs(value / y - 1)
        jumps = data(folder / (name[0] + "-jumps.json"))[tag]
        if set(jumps) != {"axial", "lateral", "mantle", "remaining"}:
            raise ValueError("face partition")
        if sum(v["faces"] for v in jumps.values()) != {"H": 18354, "A": 18302}[name[0]]:
            raise ValueError("incomplete")
        checks[tag].update(
            global_response=gap < 0.01,
            order_response=delta < 0.001,
            opening=max(map(max, opening["vm"])) < 0.03,
            c0=max(r["gap_mm"] for r in jumps.values()) < 1e-9,
            axial=(name[1] != "1" or jumps["axial"]["peak_mpa"] < 1e-7),
        )
        summary[name] = dict(
            free=run["free"],
            response=value,
            relative=gap,
            order_delta=delta,
            opening=opening,
            rim=stats,
            condition={k: t["condition1"] for k, t in run["conditioning"].items()},
            traction_rms_mpa={k: v["traction_rms_mpa"] for k, v in jumps.items()},
        )
    for key in "HA":
        for q in (4, 6):
            suffix = "4" if q == 4 else ""
            b = key + "b" + suffix
            s = key + "1" + suffix
            delta = (runs[s]["energy"] - runs[b]["energy"]) * (1 if load == "U" else -1)
            checks[key + "1" + load + str(q)]["galerkin"] = delta >= -1e-10
    before = data(folder / ("bern-" + load + ".json"))
    checks["H0" + load + "6"]["bernstein"] = (
        abs(response(before, load) / numbers["H0"] - 1) < 1e-8
        and data(folder / "H-locate.json")["H0" + load + "6"] < 1e-9
    )
    groups = {
        g: group(sites["group"] == g, near, sol, ref, load, xyz)
        for g in np.unique(sites["group"])
    }
    for name in NAMES:
        checks[name + load + "6"]["order_tensor"] = all(
            s["variants"][name]["order_pass"] for s in groups.values()
        )
    return dict(fem=y, whole=summary, checks=checks, groups=groups)


def score(folder):
    sites = np.load(folder / "sites.npz")
    ref = np.load(folder / "fem.npz")
    if len(sites["xyz"]) != 1632:
        raise ValueError("incomplete floor")
    return {load: score_load(folder, load, sites, ref) for load in "PU"}


def main(folder, verify=False):
    raw = json.dumps(score(folder), indent=2, allow_nan=False) + "\n"
    p = folder / "scores.json"
    if verify:
        if p.read_text() != raw:
            raise ValueError("replay differs")
    else:
        p.write_text(raw)
    for k, data in json.loads(raw).items():
        print(k, "L5", data["fem"])
        print(
            "failed checks",
            [
                (s, t)
                for s, row in data["checks"].items()
                for t, v in row.items()
                if not v
            ],
        )
        print("groups: spread | H0 Hb H1 A0 Ab A1")
        for name, row in data["groups"].items():
            print(
                name,
                round(100 * row["spread"]["tensor"], 3),
                "|",
                " ".join(f"{100 * r['tensor']:.3f}" for r in row["variants"].values()),
            )


if __name__ == "__main__":
    main(Path(sys.argv[1]), "--check" in sys.argv)
