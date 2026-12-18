"""Post-hoc attribution, no refit. Use the same physical station coordinates."""

import json
from pathlib import Path

import numpy as np
from atlas import load
from bubbles import sites
from material_sites.verify import Field, physical
from readback_trial import mises
from run import ROOT


def effect(q):
    p = ROOT / "docs/results/opening-bevel-fit"
    xyz = np.load(p / "stresses.npz")["xyz"]
    mat = load("job.json")["material"]
    f = Field(sites())
    base = np.load("control/stresses.npz")[str(q)]
    new = np.load("hybrid/stresses.npz")[str(q)]
    u = np.load(f"hybrid{q}.npz")["u"]
    m = physical(f, xyz.reshape(-1, 3), u, mat)[1].reshape(new.shape)
    u0 = np.load(f"control{q}.npz")["u"]
    raw = physical(f, xyz.reshape(-1, 3), u0, mat)[1].reshape(new.shape)
    if np.max(abs(raw - base)) > 1.0e-6:
        raise ValueError("control inverse inconsistency")
    rows = []
    for i, j in np.ndindex(2, 2):

        def size(x):
            return np.linalg.norm(x[i, j]) / np.linalg.norm(base[i, j])

        a, b = mises(base[i, j]), mises(new[i, j])
        k = a.argmax()
        rows.append(
            dict(
                net_change=size(new - base),
                local=size(new - m),
                redistributed=size(m - base),
                peak_before=int(k),
                peak_after=int(b.argmax()),
                peak_delta=b.max() - a.max(),
                at_old_peak_local=b[k] - mises(m[i, j, k]),
                at_old_peak_redistributed=mises(m[i, j, k]) - a[k],
            )
        )
    return rows


if __name__ == "__main__":
    results = {q: effect(q) for q in (4, 6)}
    Path("effects.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
