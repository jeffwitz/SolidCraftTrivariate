"""Frozen C5-P turn comparison. No FEM observations enter the solves or masks."""

from pathlib import Path
import sys
import numpy as np
from graded import PREVIOUS
from readout import controls, describe, errors, vm
from compare import data, invariant, checks, baselines, change, goals, HEX_SHA
from turn_audit import dump
from reserve import positions

TAGS = ("Tq4", "Tq6")


def describe_all(tensors, xyz):
    out = {}
    for key, s in tensors.items():
        assert s.shape == (*xyz.shape, 3)
        v = invariant(s)
        d = describe(s, xyz, tensors["P5"])
        np.testing.assert_allclose(
            errors(v, vm(tensors["P5"])), d["vm"], rtol=0.0, atol=1.0e-14
        )
        out[key] = d
    return out


def verdict(rows, refs, reserved, stability, transfer_delta):
    final = rows["Tq6"]
    g = goals(rows["L2q6"], final, refs)
    # The first experiment's L0 refinement target is not the turn goal.
    del g["target"], g["refinement"]
    numerical = (
        all(all(rows[k]["checks"].values()) for k in TAGS) and stability["passed"]
    )
    g["numerical"] = numerical
    g["accuracy_both"] = all(
        g[k]["energy"] and all(g[k]["lines"]) for k in ("q8", "host")
    )
    g["exposed"] = {
        "vm_lower": bool(np.all(np.array(final["vm"]) < rows["L2q6"]["vm"])),
        "primary_peaks": bool(np.max(np.array(final["distance_mm"])[:, 0]) <= 0.15),
        "energy": final["energy_error"] < 0.001,
    }
    g["reserve"] = {
        "vm_lower": bool(
            np.all(np.array(reserved["Tq6"]["vm"]) < reserved["L2q6"]["vm"])
        ),
        "fem_spread": bool(np.max(reserved["P4"]["vm"]) <= 0.01),
        "stable": bool(np.max(transfer_delta) < 0.005),
    }
    g["local"] = numerical and all(g["exposed"].values())
    g["transfer"] = numerical and all(g["reserve"].values())
    return g


def evaluate(root, fields, reserve):
    raw = controls()
    base = data(PREVIOUS / "metrics.json")
    refs = baselines(PREVIOUS, raw)
    assert base["mesh"] == HEX_SHA
    plan = data(root / "plan.json")
    assert plan == data(PREVIOUS.parent / "recipe-turn-thb/plan.json")
    hierarchy = data(root / "audit.json")
    inv = hierarchy["probes"]
    assert inv["ties"] == inv["missing"] == 0 and inv["worst_mm"] < 1.0e-9
    assert hierarchy["coefficients_identical"] and hierarchy["clamp_preserved"]
    recovery = data(root / "control.json")
    assert set(recovery) == set(refs) and max(recovery.values()) <= 1.0e-7
    np.testing.assert_array_equal(reserve["xyz"], positions(raw["xyz"]))
    old = {k: fields[k][:2] for k in ("L2q6", *TAGS)}
    np.testing.assert_allclose(
        old["L2q6"], np.load(PREVIOUS / "stresses.npz")["L2q6"], atol=1.0e-7, rtol=0.0
    )
    seen = describe_all(dict(old, P5=raw["P5"]), raw["xyz"])
    new = {k: fields[k][2:] for k in old}
    new.update({k: reserve[k] for k in refs})
    transfer = describe_all(new, reserve["xyz"])
    rows = {"L2q6": base["fitted"]["L2q6"]}
    for tag in TAGS:
        row = data(root / (tag + ".json"))
        assert row["free"] == plan["free"] and row["order"] == int(tag[-1])
        jump = data(root / (tag + "-jump.json"))
        gate = checks(row, jump)
        gate["turn_budget"] = row["free"] <= 380000
        rows[tag] = dict(
            **row,
            **seen[tag],
            checks=gate,
            traction=jump,
            worst=data(root / (tag + "-peak.json")),
            energy_error=abs(row["energy"] / refs["P5"]["energy"] - 1),
        )
    stability = change(*(rows[k] for k in TAGS), [old[k] for k in TAGS])
    delta = errors(*(vm(new[k]) for k in TAGS)).tolist()
    return dict(
        mesh=HEX_SHA,
        reference=refs,
        fitted=rows,
        reserved=transfer,
        order_change=stability,
        reserved_change=delta,
        hierarchy=hierarchy,
        reference_recovery_mpa=recovery,
        verdict=verdict(rows, refs, transfer, stability, delta),
    )


def run(root, verify):
    fields = (
        np.load(root / "stresses.npz")
        if verify
        else {k: np.load(root / (k + "-stress.npy")) for k in ("L2q6", *TAGS)}
    )
    result = evaluate(root, fields, np.load(root / "control.npz"))
    if verify:
        assert result == data(root / "metrics.json")
    else:
        dump(root, "metrics", result)
        np.savez_compressed(root / "stresses.npz", **fields)
    for key in ("fitted", "reserved"):
        for k, r in result[key].items():
            print(
                key,
                k,
                "VM %",
                100 * np.array(r["vm"]).ravel(),
                "distance",
                np.array(r["distance_mm"]).ravel(),
            )
    print(result["verdict"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(Path(sys.argv[1]), "--verify" in sys.argv[2:])
