"""Post-solve comparison only, original full-load oracle and gates."""

import json
from pathlib import Path
import numpy as np
import check
from run import require
from material_intervals import inputs, REF, quad
from read_field import measure


def main():
    m = json.loads(
        require(
            REF / "metrics.json",
            "c6a121c763e0617ee97f0910f9a5e1153793442dfc56f14214639b237c0d87f1",
        )
    )["fem"][-1]
    require(
        REF / "stresses.npz",
        "eacd156572c59e0be551caa54cb59668228a3c297a8b53a96ffdb6745264bcc5",
    )
    raw = np.load(REF / "stresses.npz")
    x = raw["xyz"]
    target = raw["P5"]
    assert x.shape == (2, 2, 2224, 3)
    d, j = inputs()
    scores = {}
    fields = {}
    t, w = quad([0.0, 1.0], 4)
    area = sum(w @ (c(t)[:, 1] * c(t, 1)[:, 0]) for c in d.side)
    ideal = json.loads((REF / "material.json").read_text())["ideal_mm3"]
    for arm in ["bulk", "offset"]:
        for q in ["6", "9"]:
            tag = arm + q
            sol = json.loads(Path(tag + ".json").read_text())
            sig, faces = measure(d, j["material"], x, tag)
            fields[tag] = sig
            sol["bevel"] = (
                d.bevel * (np.ptp(d.box[0]) * (np.ptp(d.box[2]) - d.radius) - area)
                - sol["front"]
            )
            sol["energy_error"] = abs(sol["energy"] / m["energy"] - 1)
            sol["base_pass"] = bool(
                max(abs(sol[k] / m[k] - 1) for k in ["volume", "area"]) <= 0.001
                and abs(sol["bevel"] / ideal - 1) <= 0.001
                and sol["energy_error"] <= 0.01
                and max(sol["residual"], sol["imbalance"]) < 1e-8
            )
            rows = [
                check.score(x[i, k], sig[i, k], target[i, k], k)
                for i, k in np.ndindex(2, 2)
            ]
            scores[tag] = dict(
                **sol,
                profiles=rows,
                faces=faces,
                profiles_pass=all(r["passed"] for r in rows),
                faces_pass=all(r["passed"] for r in faces),
            )
            print(
                tag,
                sol["energy_error"],
                [(r["vm"], r["error"], r["motion"], r["passed"]) for r in rows],
                faces,
                flush=True,
            )
        a, b = arm + "6", arm + "9"
        scores[arm] = check.sensitivity(
            fields[a], fields[b], scores[a]["energy"], scores[b]["energy"]
        )
    np.savez_compressed("stresses.npz", **fields)
    Path("metrics.json").write_text(
        json.dumps(scores, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
