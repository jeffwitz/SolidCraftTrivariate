"""Frozen common signed displacements and raw tensors, no nodal averaging."""

import json
from pathlib import Path
import numpy as np
import check
from skin import TRAVEL, require


def load(name):
    return json.loads(Path(name + ".json").read_text())


def valid(s):
    return bool(
        max(s["balance"], s.get("base_only", 0.0), s["residual"]) < 1e-8
        and s["trace"] < 1e-9
        and abs(2 * s["energy"] / (s["reaction"] * TRAVEL) - 1) < 1e-8
    )


def main():
    x = np.load("probes.npz")["xyz"]
    require(x.shape == (2, 2, 2224, 3), "incomplete stations")
    tr = load("traces")
    fields = dict(np.load("samples.npz"))
    for key in ["fine", "coarse"]:
        fields[key] = np.load(key + "-stress.npy")
    fine = load("fine")
    out = {}
    ref = fields["fine"]
    for key, z in fields.items():
        require(z.shape == (*x.shape, 3) and np.isfinite(z).all(), "missing component")
        info = load(key)
        profiles = [
            check.score(x[i, j], z[i, j], ref[i, j], j) for i, j in np.ndindex(2, 2)
        ]
        errors = {
            k + "_error": abs(info[k] / fine[k] - 1) for k in ["reaction", "energy"]
        }
        out[key] = dict(
            **info,
            **errors,
            profiles=profiles,
            algebra=valid(info),
            global_pass=bool(max(errors.values()) <= 0.01),
            profile_pass=all(v["passed"] for v in profiles),
            bonds=tr.get(key),
        )
        print(
            key, info["reaction"], info["energy"], errors["reaction_error"], valid(info)
        )
        for p in profiles:
            print(
                "   ",
                *(f"{p[k]:.6g}" for k in ["vm", "peak", "ref", "error", "motion"]),
                p["same"],
                p["passed"],
            )
    out["reference_resolved"] = bool(
        valid(fine)
        and valid(out["coarse"])
        and out["coarse"]["energy_error"] <= 0.01
        and max(p["vm"] for p in out["coarse"]["profiles"]) <= 0.05
    )
    for arm in ["bulk", "band"]:
        a, b = arm + "6", arm + "9"
        out[arm] = check.sensitivity(
            fields[a], fields[b], out[a]["energy"], out[b]["energy"]
        )
        out[arm]["qualified"] = bool(
            out["reference_resolved"]
            and out[arm]["passed"]
            and all(
                out[tag]["algebra"]
                and out[tag]["profile_pass"]
                and out[tag]["global_pass"]
                and all(t["passed"] for t in tr[tag])
                for tag in [a, b]
            )
        )
        print(arm, out[arm])
    Path("metrics.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    np.savez_compressed("stresses.npz", **fields)


if __name__ == "__main__":
    main()
