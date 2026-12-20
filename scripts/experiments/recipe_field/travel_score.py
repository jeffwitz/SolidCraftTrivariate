"""Score the predeclared U reactions and unregistered stress profiles, separately from P."""

import argparse
import json
from pathlib import Path
import numpy as np
from compare import data, invariant, HEX_SHA
from maps import Field
from readout import controls, describe, errors, locate, sample
from travel import RESULTS, checked, setup, target


def imposed_field(root, tag, space, selected):
    with np.load(root / (tag + ".npz")) as file:
        np.testing.assert_array_equal(file["levels"], space.levels)
        np.testing.assert_array_equal(file["faces"], [(e, *s) for e, s in selected])
        u = file["u"]
    if u.shape != (space.n, 3) or not np.isfinite(u).all() or u[~space.free].any():
        raise ValueError("bad displacement array or violated clamp")
    return Field(space, u)


def readback(root, tags):
    s, patch = setup(False)
    xyz = controls()["xyz"]
    owners, x, info = locate(s.mesh, xyz)
    if info["missing"] or info["ties"]:
        raise ValueError(info)
    print("inversion", info, flush=True)
    tensors = {}
    for tag in tags:
        field = imposed_field(root, tag, s, patch)
        tensors[tag] = sample(field, owners, x, xyz)
    return info, tensors


def profiles(tensors):
    # The P archive contributes coordinates only. These FEM stresses are the
    # independent zero-pressure, pointwise displacement reference (not M).
    xyz = controls()["xyz"]
    raw = checked(
        "dirichlet-crossing/stresses.npz",
        "2f1269454ad49ad3a9c14e83268a68186b41271944694c8fb0846dcfb0248f01",
    )
    with np.load(raw) as f:
        fem = f["Uref"]
    with np.load(RESULTS / "native-offset-thb/stresses.npz") as f:
        extra = {name: f[name] for name in ["bulkYq9", "offsetYq9"]}
    all_fields = {"Uref": fem, **tensors, **extra}
    for val in all_fields.values():
        if val.shape != fem.shape or val.shape != (*xyz.shape, 3):
            raise ValueError("incompatible station order")
        invariant(val)
    return {k: describe(v, xyz, fem) for k, v in all_fields.items()}


def field_checks(tag, r, d):
    pressure = tag == "P4"
    local = tag == "local"
    a = r["trace"]["selected"]
    b = r["trace"].get("outside")
    tests = {
        "linear_system": max(r["work_error"], r["imbalance"], r["residual"]) < 1e-8,
        "affine": r["affine_max"] < 1e-8,
        "budget": r["peak_KiB"] <= 15 * 1024**2 and r["free"] <= 450000,
        "area": abs(a["area"] + (b["area"] if b else 0) - r["area"]) < 1e-7 * r["area"],
    }
    if pressure:
        tests["pressure_mean"] = (
            abs(a["mean"] / (-2 * r["energy"] / r["area"]) - 1) < 1e-8
        )
        tests["top_load"] = (
            r["imposed"] == 0 and abs(r["force"][2] / r["area"] + 1) < 1e-8
        )
    else:
        tests.update(
            z_only=r["imposed"] > 0 and r["reaction"][:2] == [0, 0],
            no_pressure=r["force"] == [0, 0, 0],
            trace=r["target_mm"] == d
            and max(a["max_about_d"], a["rms_about_d"]) < 1e-8 * abs(d),
            sliding=a["tangent_max"] > 0,
            conjugacy=abs(2 * r["energy"] / (d * r["reaction"][2]) - 1) < 1e-8,
        )
    if local:
        tests["local_only"] = bool(
            b
            and 0 < a["area"] < r["area"]
            and b["max_about_d"] > 1e-6 * abs(d)
            and b["stdev"] > 1e-6 * abs(d)
        )
    else:
        tests["whole_top"] = b is None
    return tests


def scale_to_pressure(r, p):
    # This identity uses linearity, homogeneous clamp and no simultaneous
    # tractions. It is not a new FEM reference or a traction-equivalent load.
    mean = -2 * p["energy"] / p["area"]
    factor = mean / r["target_mm"]
    return dict(
        mean_mm=mean,
        scale=factor,
        reaction_N=r["reaction"][2] * factor,
        energy_Nmm=r["energy"] * factor**2,
    )


def evaluate(root, info, tensors):
    fem = target()
    p5 = data(RESULTS / "opening-bevel-fit/metrics.json")["fem"][-1]
    np.testing.assert_allclose(
        -2 * p5["energy"] / p5["area"], fem["d"], atol=1e-16, rtol=0
    )
    original = data(RESULTS / "recipe-turn-thb/Tq6.json")
    rows = {tag: data(root / (tag + ".json")) for tag in ["U4", "U6", "P4", "local"]}
    q4, q6 = rows["U4"], rows["U6"]
    desc = profiles(tensors)
    comp = desc["U6"]
    change = errors(invariant(tensors["U4"]), invariant(tensors["U6"]))
    reaction = abs(q6["reaction"][2] / fem["reaction"] - 1)
    qdelta = abs(q4["reaction"][2] / q6["reaction"][2] - 1)
    checks = {k: field_checks(k, v, fem["d"]) for k, v in rows.items()}
    verdict = dict(
        enforcement=all(all(v.values()) for v in checks.values()),
        inversion=not info["missing"] and not info["ties"],
        order_stability=bool(qdelta < 0.001 and change.max() < 0.005),
        reaction=reaction < 0.01,
        primary=all(row[0] < 0.03 for row in comp["vm"]),
        secondary=all(row[1] < 0.03 for row in comp["vm"]),
        primary_locations=all(row[0] < 0.15 for row in comp["distance_mm"]),
    )
    return dict(
        mesh=HEX_SHA,
        ref=fem,
        inversion=info,
        profiles=desc,
        checks=checks,
        order=dict(vm=change.tolist(), reaction=qdelta),
        error=dict(reaction=reaction, energy=abs(q6["energy"] / fem["energy"] - 1)),
        own_mean=dict(
            adapted_q4=scale_to_pressure(q4, rows["P4"]),
            original_q6=scale_to_pressure(q6, original),
        ),
        verdict=verdict,
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument(
        "--verify",
        action="store_true",
        help="check archive, including coefficient re-evaluation; no writes",
    )
    args = parser.parse_args()
    root = args.root
    info, tensors = readback(root, ("U4", "U6"))
    record = evaluate(root, info, tensors)
    if args.verify:
        with np.load(root / "stresses.npz") as raw:
            for k, v in tensors.items():
                np.testing.assert_allclose(raw[k], v, atol=1e-11, rtol=1e-11)
            tensors = {k: raw[k] for k in tensors}
        assert evaluate(root, info, tensors) == data(root / "metrics.json")
    else:
        np.savez_compressed(root / "stresses.npz", **tensors)
        (root / "metrics.json").write_text(
            json.dumps(record, indent=2, allow_nan=False) + "\n"
        )
    print(json.dumps(record["verdict"]))
