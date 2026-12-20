"""Frozen ten-field comparison. Preserve both mesh pairs, orders and panels."""

import sys
from pathlib import Path
import numpy as np
from axial_score import (
    check,
    compare,
    data,
    grade,
    RESULTS,
    checked,
    controls,
    describe,
)
from oracle_score import archive, groups, PANELS, controls as references, score
from rim_score import metrics, response
from cubic_read import verify

OLD = RESULTS / "axial-floor-fem"
NAMES = tuple(k + f for k in "HA" for f in "0b1cs")


def global_checks(
    root, load, y, *, names=NAMES, folders=None, pairs=("bc", "1s", "sc")
):
    geo = data(RESULTS / "recipe-dirichlet/P4.json")
    far = controls()
    prior = (
        far["P5"]
        if load == "P"
        else np.load(
            checked(
                "dirichlet-crossing/stresses.npz",
                "2f1269454ad49ad3a9c14e83268a68186b41271944694c8fb0846dcfb0248f01",
            )
        )["Uref"]
    )
    rim = np.load(RESULTS / "mixed-bezier/fem.npz")
    tapered = np.load(RESULTS / "mixed-bezier/sites.npz")["tapered"]
    checks = {}
    table = {}
    energies = {}
    for name in names:
        k, kind = name
        folder = folders[kind] if folders else (root if kind in "cs" else OLD)
        records = {}
        for q in (4, 6):
            tag = name + load + str(q)
            row = records[q] = data(folder / (tag + ".json"))
            checks[tag] = check(row, load, geo)
            energies[tag] = row["energy"]
        jumps = data(folder / (k + "-jumps.json"))
        audit = jumps["audit"]
        if max(audit.values()) > 1e-8:
            raise ValueError("incompatible columns")
        J = jumps[tag]
        if (
            set(J) != {"axial", "lateral", "mantle", "remaining"}
            or sum(v["faces"] for v in J.values()) != {"H": 18354, "A": 18302}[k]
            or J["axial"]["faces"] != {"H": 192, "A": 180}[k]
        ):
            raise ValueError("wrong faces")
        v = response(row, load)
        dq = abs(response(records[4], load) / v - 1)
        err = {a: abs(v / b - 1) for a, b in y.items()}
        with np.load(root / (tag + "-stress.npz")) as stress:
            opening = describe(stress["opening"], far["xyz"], prior)
            fillet = {}
            for label, m in [("straight", ~tapered), ("tapered", tapered)]:
                fillet[label] = dict(
                    **metrics(stress["rim"][m], rim[load + "5"][m]),
                    spread=metrics(rim[load + "4"][m], rim[load + "5"][m]),
                )
        checks[tag].update(
            global_response=max(err["N1"], err["L5"]) < 0.01,
            order_response=dq < 0.001,
            opening=max(map(max, opening["vm"])) < 0.03,
            c0=max(r["gap_mm"] for r in J.values()) < 1.0e-9,
            axial=kind not in "1se" or J["axial"]["peak_mpa"] < 1.0e-7,
        )
        table[name] = dict(
            free=row["free"],
            response=v,
            relative=err,
            order_delta=dq,
            opening=opening,
            rim=fillet,
            condition={key: z["condition1"] for key, z in row["conditioning"].items()},
            traction_rms_mpa={key: z["traction_rms_mpa"] for key, z in J.items()},
        )
    for k in "HA":
        audit = data(root / (k + "-audit.json"))
        if max(audit["nested"].values()) >= 1.0e-8:
            raise ValueError("transfer")
        checks[k + "s" + load + "6"]["near_dof"] = (
            abs(table[k + "s"]["free"] / table[k + "0"]["free"] - 1) <= 0.01
        )
        for q in "46":
            for small, big in pairs:
                left, right = (k + f + load + q for f in (small, big))
                checks[right]["nested_" + small] = (
                    energies[left] - energies[right]
                ) * (1 if load == "U" else -1) >= -1.0e-10
    return dict(whole=table, checks=checks)


def signal(row, control, spread):
    delta = {k: float(row[k]["tensor"] - control[k]["tensor"]) for k in ("N0", "N1")}
    stable = delta["N0"] * delta["N1"] > 0
    return dict(**delta, stable=stable, clear=stable and abs(delta["N1"]) > spread)


def local(x, mask, measured, ref):
    pts = x[mask]
    result = {}
    for name, r in measured.items():
        a, u = r[6]
        row = result[name] = {}
        for tag, (b, v) in ref.items():
            row[tag] = compare(a[mask], b[mask], u[mask], v[mask], pts)
        row["order"] = metrics(r[4][0][mask], a[mask])
    spreads = {}
    for pair, left, right in [("N", "N0", "N1"), ("L", "L4", "L5")]:
        spreads[pair] = metrics(ref[left][0][mask], ref[right][0][mask])
        for name, row in result.items():
            row[pair + "gate"] = grade(
                spreads[pair], row[right], result[name[0] + "0"][right]
            )
    for k in "HA":
        row = result[k + "s"]
        row["vs"] = {
            kind: signal(row, result[k + kind], spreads["N"]["tensor"])
            for kind in "0b1c"
            if k + kind in result
        }
    return dict(n=len(pts), spread=spreads, results=result)


def analyze(root, oracle):
    expected = score(oracle)
    if expected != data(oracle / "scores.json") or not all(
        v["accepted"] for v in expected["whole"].values()
    ):
        raise ValueError("reference")
    for k in "HA":
        verify(root, k)
    out = {}
    sites = np.load(oracle / "sites.npz")
    xyz = sites["xyz"]
    for load in "PU":
        ref = references(oracle, load)
        r = out[load] = global_checks(root, load, expected["whole"][load]["response"])
        measured = {}
        for name in NAMES:
            measured[name] = {}
            for q in (4, 6):
                with np.load(root / (name + load + str(q) + "-stress.npz")) as f:
                    np.testing.assert_array_equal(xyz, f["xyz"])
                    measured[name][q] = f["near"], f["u"]
        for panel in PANELS:
            r[panel] = {
                g: local(xyz, m, measured, ref) for g, m in groups(sites, panel)
            }
            for name in NAMES:
                r["checks"][name + load + "6"]["order_tensor_" + panel] = all(
                    row["results"][name]["order"]["tensor"] < 0.01
                    for row in r[panel].values()
                )
    return out


if __name__ == "__main__":
    root, oracle = map(Path, sys.argv[1:3])
    result = analyze(root, oracle)
    archive(root / "scores.json", result, "--check" in sys.argv)
    for load, r in result.items():
        print(
            load,
            "failed",
            [(k, v) for k, t in r["checks"].items() for v, ok in t.items() if not ok],
        )
        for panel in PANELS:
            print(panel, "spread", " ".join(NAMES))
            for group, row in r[panel].items():
                print(
                    group,
                    "%.3f" % (row["spread"]["N"]["tensor"] * 100),
                    " ".join(
                        "%.3f" % (a["N1"]["tensor"] * 100)
                        for a in row["results"].values()
                    ),
                )
