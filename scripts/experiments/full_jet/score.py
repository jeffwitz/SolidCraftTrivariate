"""Frozen complete-body score. Do not import into the extraction or solver."""

import json
from pathlib import Path
import numpy as np
import check
from full_jet_field import Field
from run import ROOT, require


def measure(field, q, ref, xyz, target):
    sample = field.sampler(np.load(f"u{q}.npy"))
    sol = json.loads(Path(f"q{q}.json").read_text())
    mat = field.job["material"]
    parents = {p["id"]: p for p in field.body["parents"]}
    s = check.probe_cells(
        parents, field.cells, xyz.reshape(-1, 3), mat, sample
    ).reshape(target.shape)
    t = check.contacts(field.body, field.cells, sample, mat)
    if t["count"] != 2190 or xyz.shape != (2, 2, 2224, 3):
        raise ValueError("incomplete evaluation")
    out = check.assess(f"jets{q}", sol, ref, xyz, s, target, t, [])
    print(
        q,
        out["energy_error"],
        t,
        [(r["vm"], r["error"], r["motion"]) for r in out["profiles"]],
        flush=True,
    )
    return out, s


def main():
    old = ROOT / "docs/results/opening-bevel-fit"
    metrics = json.loads(
        require(
            old / "metrics.json",
            "c6a121c763e0617ee97f0910f9a5e1153793442dfc56f14214639b237c0d87f1",
        )
    )
    require(
        old / "stresses.npz",
        "eacd156572c59e0be551caa54cb59668228a3c297a8b53a96ffdb6745264bcc5",
    )
    results = {}
    stress = {}
    field = Field()
    with np.load(old / "stresses.npz") as raw:
        for q in ("10", "14"):
            results[q], stress[q] = measure(
                field, q, metrics["fem"][-1], raw["xyz"], raw["P5"]
            )
    results["order"] = check.sensitivity(
        *stress.values(), results["10"]["energy"], results["14"]["energy"]
    )
    Path("metrics.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
    np.savez_compressed("stresses.npz", **stress)


if __name__ == "__main__":
    main()
