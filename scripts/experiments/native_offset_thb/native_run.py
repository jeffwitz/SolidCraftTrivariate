"""Frozen U replay, same hierarchy and Cartesian unknowns as the paired study."""

from pathlib import Path
import sys
import json
import numpy as np
import scipy.sparse as sp
from native_domain import setup, integration
from forms import patch, matrix, top_integrals
from solve import upper_trace, run
from material_intervals import require


def assemble(q):
    _, job, traces, st = setup()
    s, E, c, *_ = st
    D, L, info = integration(traces, s, q)
    f = top_integrals(s, E, L)
    mask = upper_trace(traces.physical, s, E)
    require(np.array_equal(mask, f > 0) and np.all(f[~mask] == 0), "trace integration")
    require(abs(f.sum() - info["area"]) < 1e-8, "top area")
    print("top", mask.sum(), flush=True)
    np.save(f"top{q}", mask)
    mat = job["material"]
    K = matrix(s, E, D, mat)
    info.update(patch(K, c, s, mat, info["volume"]))
    Path(f"form{q}.json").write_text(json.dumps(info))
    sp.save_npz(f"K{q}", K, compressed=False)


def solve(q, hybrid):
    _, _, traces, st = setup()
    s, E, c, *_ = st
    mask = np.load(f"top{q}.npy")
    require(np.array_equal(mask, upper_trace(traces.physical, s, E)), "stale trace")
    K = sp.load_npz(f"K{q}.npz")
    base = np.repeat(c[:, 1] == s[2].t[0], len(s[1].c))
    top = np.zeros(K.shape[0], bool)
    top[2::3] = mask
    diag = K.diagonal().reshape(-1, 3).max(1)
    free = np.repeat((diag > diag.max() * 1e-11) & ~base, 3) & ~top
    n = K.shape[0]
    if hybrid:
        B, C = (sp.load_npz(f"{k}{q}.npz") for k in "BC")
        K = sp.bmat([[K, B], [B.T, C]], format="csr")
        free = np.r_[free, np.ones(C.shape[0], bool)]
        top = np.r_[top, np.zeros(C.shape[0], bool)]
    run(("offset" if hybrid else "bulk") + f"Yq{q}", K, free, top, base, n)


if __name__ == "__main__":
    q = int(sys.argv[2])
    op = sys.argv[1]
    if op == "assemble":
        assemble(q)
    elif op in ("bulk", "offset"):
        solve(q, op == "offset")
    else:
        raise ValueError(op)
