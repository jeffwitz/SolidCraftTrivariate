"""Check reaction by nonzero trace rows of the reduced (pre-clamp) matrix."""

import json
import numpy as np
import scipy.sparse as sp
from model import Model, OUT
from enrich import blocks, active


def verify(m, q, name, mat):
    z = np.load(OUT / f"{name}{q}.npz")
    u = z["u"]
    d = np.load(OUT / f"f{q}.npz")
    f = d["f"]
    b = d["b"]
    p = sp.eye(m.size, format="csr") if name == "raw" else m.P
    r = mat @ u.ravel() - f
    if name.startswith("L"):
        C, _ = blocks(int(name[1]), q)
        r += C @ z["v"].ravel()
    r = p.T @ r.reshape(-1, 3)
    reaction = r[np.unique(p[b].indices)].sum(0)
    applied = f.reshape(-1, 3).sum(0)
    err = np.linalg.norm(applied + reaction) / np.linalg.norm(applied)
    assert np.max(abs(u[b])) < 1e-12 and err < 1e-8
    print(name, q, reaction, err, flush=True)
    return dict(reaction=reaction.tolist(), imbalance=err)


if __name__ == "__main__":
    m = Model()
    res = {}
    for q in (13, 9):
        K = sp.load_npz(OUT / f"K{q}.npz")
        for name in ["raw", "lift", "L3q"] + (["L0q", "L1q", "L2q"] if q == 13 else []):
            res[name + str(q)] = verify(m, q, name, K)
    for i in [0, 1]:
        a, b = [active(i, q, 3) for q in (9, 13)]
        assert (a != b).nnz == 0
    (OUT / "reaction.json").write_text(json.dumps(res, indent=2) + "\n")
