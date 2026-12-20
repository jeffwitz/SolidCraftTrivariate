"""Score the frozen C5-P trial. The controls play no role in the fitted solve."""

import json
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np
from profiles import read
from space import DATA
from readout import REF, controls, describe, vm, errors

TAGS = ("L0q4", "L1q4", "L2q4", "L0q6", "L2q6")
HOST_SHA = "29a74be30f302a3b91e87a8826adaa8b9f43ad97eabbd390b68f85ef6faab321"
HEX_SHA = "a28ec0f337f32592f09862934e68c6a9da48777cf3692d910dcff208439dcbe8"


def data(path, digest=None):
    blob = path.read_bytes()
    if digest and sha256(blob).hexdigest() != digest:
        raise ValueError(f"wrong input: {path.name}")
    return json.loads(blob)


def invariant(stress):
    # Independent principal-value check for the order of axes and VM formula.
    if not np.all(np.isfinite(stress)) or not np.array_equal(
        stress, stress.swapaxes(-1, -2)
    ):
        raise ValueError("not finite symmetric tensors")
    eig = np.linalg.eigvalsh(stress)
    actual = np.linalg.norm(eig - np.roll(eig, 1, axis=-1), axis=-1) / np.sqrt(2.0)
    np.testing.assert_allclose(vm(stress), actual, atol=1.0e-12, rtol=1.0e-12)
    return actual


def baselines(directory, raw):
    m = data(
        REF / "metrics.json",
        "c6a121c763e0617ee97f0910f9a5e1153793442dfc56f14214639b237c0d87f1",
    )
    p4, p5 = m["fem"]
    ref = p5["energy"]
    result = {}
    for tag, obj in [("P5", p5), ("P4", p4), ("q8", m["q8"])]:
        invariant(raw[tag])
        d = describe(raw[tag], raw["xyz"], raw["P5"])
        d.update(
            energy=obj["energy"],
            free=obj.get("free", obj.get("dofs")),
            energy_error=abs(obj["energy"] / ref - 1),
        )
        result[tag] = d
    host = data(directory / "solidcore.json", HOST_SHA)["0.001"]
    s = host["strain_energy_n_mm"]
    result["host"] = dict(
        energy=s,
        free=host["free_dofs"],
        energy_error=abs(s / ref - 1),
        elapsed_s=host["seconds"],
        vm=host["P5"],
        station=host["stations"],
        peak_mpa=host["peak_mpa"],
    )
    return result


def checks(row, jump):
    model = read(REF / "inputs.zip")
    geom = data(DATA / "report.json")
    assert geom["after"]["sha256"] == HEX_SHA
    x0, x1, y0, y1, _ = model.bounds
    a = (
        float((x1 - x0 - 2 * model.radius) * (y1 - y0 - 2 * model.radius))
        - geom["reference"]["through_area"]
    )
    vol = geom["reference"]["after"]
    return dict(
        budget=row["free"] <= 450000 and row["peak_KiB"] <= 15 * 2**20,
        reproduction=row["affine_max"] < 1e-8,
        trace=jump["max_gap_mm"] < 1e-8,
        equilibrium=max(row["residual"], row["imbalance"]) < 1e-8,
        area=abs(row["area"] / a - 1) < 1e-4,
        volume=abs(row["volume"] / vol - 1) < 1e-4,
    )


def change(low, high, fields):
    delta = abs(low["energy"] / high["energy"] - 1)
    v = errors(*(vm(f) for f in fields))
    return dict(
        energy=delta, vm=v.tolist(), passed=bool(delta < 0.001 and max(v[:, 0]) < 0.005)
    )


def goals(base, final, refs):
    e = final["energy_error"]
    p = np.asarray(final["vm"])[:, 0]
    result = dict(
        target=bool(e < 0.01 and max(p) < 0.03),
        refinement=bool(
            e <= base["energy_error"] and np.all(p < np.asarray(base["vm"])[:, 0])
        ),
    )
    for name in ("q8", "host"):
        other = refs[name]
        result[name] = dict(
            energy=bool(e <= other["energy_error"]),
            lines=(p <= np.asarray(other["vm"])[:, 0]).tolist(),
            free=final["free"] <= other["free"],
        )
    result["strong"] = all(
        result[k]["energy"] and all(result[k]["lines"]) and result[k]["free"]
        for k in ("q8", "host")
    )
    return result


def evaluate(root):
    raw = controls()
    refs = baselines(root, raw)
    rows = {}
    fields = {}
    probes = data(root / "probes.json")
    hier = data(root / "hierarchy.json")
    assert probes["missing"] == probes["ties"] == 0 and probes["worst_mm"] < 1e-9
    for tag in TAGS:
        r = data(root / (tag + ".json"))
        u = np.load(root / (tag + "-stress.npy"))
        assert u.shape == raw["P5"].shape and tag == f"L{r['level']}q{r['order']}"
        fields[tag] = u
        v = invariant(u)
        d = describe(u, raw["xyz"], raw["P5"])
        np.testing.assert_allclose(errors(v, vm(raw["P5"])), d["vm"], atol=1e-14)
        assert d == data(root / (tag + "-profiles.json"))
        jump = data(root / (tag + "-jump.json"))
        rows[tag] = dict(
            **r,
            **d,
            traction=jump,
            checks=checks(r, jump),
            energy_error=abs(r["energy"] / refs["P5"]["energy"] - 1),
        )
    stability = {}
    for level in ("L0", "L2"):
        low, high = level + "q4", level + "q6"
        assert rows[low]["free"] == rows[high]["free"]
        stability[level] = change(rows[low], rows[high], (fields[low], fields[high]))
    verdict = goals(rows["L0q6"], rows["L2q6"], refs)
    verdict["numerical"] = all(
        all(i["checks"].values()) for i in rows.values()
    ) and all(i["passed"] for i in stability.values())
    verdict["pilot"] = (
        verdict["numerical"] and verdict["target"] and verdict["refinement"]
    )
    return dict(
        mesh=HEX_SHA,
        reference=refs,
        fitted=rows,
        probes=probes,
        hierarchy=hier,
        order_change=stability,
        verdict=verdict,
    ), fields


def run(root):
    result, fields = evaluate(root)
    (root / "metrics.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    np.savez_compressed(root / "stresses.npz", **fields)
    print(result["verdict"], result["order_change"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(Path(sys.argv[1]))
