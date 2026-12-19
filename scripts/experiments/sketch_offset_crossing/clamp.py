"""Separate actual base reactions from residual forces on discarded supports."""

import json
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from bands import Band, section_forms, combine
from material_intervals import inputs, axes


def audit(q):
    d, j = inputs()
    s = list(axes(d))
    K = sp.load_npz(f"K{q}.npz")
    f = np.load(f"f{q}.npy")
    force = np.outer(f, j["loads"][0]["vector_mpa"])
    base = np.arange(len(f)) % len(s[2].c) == 0
    diag = K.diagonal().reshape(-1, 3).max(1)
    removed = (diag <= diag.max() * 1e-11) & ~base
    rows = base | removed
    R = K[np.repeat(rows, 3)]
    out = {}
    for key in ["bulk", "offset"]:
        v = np.load(f"{key}{q}.npy")
        w = v[K.shape[0] :]
        res = (R @ v[: K.shape[0]]).reshape(-1, 3) - force[rows]
        if len(w):
            for clear in (False, True):
                b = Band(d, clear)
                A, _ = section_forms(b, s, q)
                B = combine(b, s, A, j["material"], True)
                res += (B[np.repeat(rows, 3)] @ w[: 3 * b.n]).reshape(-1, 3)
                w = w[3 * b.n :]
        reaction = res[base[rows]].sum(0)
        lost = res[removed[rows]].sum(0)
        load = force.sum(0)
        error = np.linalg.norm(load + reaction) / np.linalg.norm(load)
        out[key + str(q)] = dict(
            base=reaction.tolist(),
            omitted=lost.tolist(),
            base_imbalance=float(error),
            passed=bool(error < 1e-8),
        )
    return out


if __name__ == "__main__":
    results = audit(6) | audit(9)
    print(results)
    Path("clamp.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
