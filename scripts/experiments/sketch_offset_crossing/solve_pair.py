"""Identical load and cut basis in each pair; no access to the probe archive."""

import sys
import json
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from sparse_spd import Session
from material_intervals import inputs, axes, require


def solve(K, F, mask, tag, sizes):
    ind = np.flatnonzero(mask)
    A = K[ind][:, ind].tocsr()
    b = F[ind]
    scale = A.diagonal() ** (-0.5)
    H = sp.diags(scale) @ A @ sp.diags(scale)
    print(tag, H.shape, H.nnz, flush=True)
    with Session() as solver:
        u = solver.solve(H, b * scale) * scale
    v = np.zeros(len(F))
    v[ind] = u
    residual = K @ v - F
    # Resultant by the virtual translation on the complete bulk basis.
    raw = residual[: len(np.load("f" + tag[-1] + ".npy")) * 3].reshape(-1, 3)
    fixed = ~mask[: raw.size].reshape(-1, 3)
    force = F.reshape(-1, 3).sum(0)
    reaction = (raw * fixed).sum(0)
    out = dict(
        **sizes,
        free=len(u),
        energy=float(0.5 * F @ v),
        load=force.tolist(),
        reaction=reaction.tolist(),
        residual=float(np.linalg.norm(residual[ind]) / np.linalg.norm(b)),
        imbalance=float(np.linalg.norm(force + reaction) / np.linalg.norm(force)),
    )
    print(tag, out, flush=True)
    np.save(tag, v)
    Path(tag + ".json").write_text(json.dumps(out, allow_nan=False, indent=2) + "\n")


def run(q, hybrid):
    d, j = inputs()
    s = list(axes(d))
    K = sp.load_npz(f"K{q}.npz")
    f = np.load(f"f{q}.npy")
    require(
        j["supports"] == [dict(components=[0, 1, 2], select=dict(feature="start"))]
        and j["loads"][0]["select"] == dict(feature="end"),
        "job",
    )
    F = np.outer(f, j["loads"][0]["vector_mpa"]).ravel()
    diag = K.diagonal().reshape(-1, 3).max(1)
    active = diag > diag.max() * 1e-11
    active[:: len(s[2].c)] = False
    mask = np.repeat(active, 3)
    sizes = json.loads(Path(f"sizes{q}.json").read_text())
    if hybrid:
        from bands import assemble

        B, C = assemble(d, s, j["material"], q)
        K = sp.bmat([[K, B], [B.T, C]], format="csr")
        mask = np.r_[mask, np.ones(C.shape[0], bool)]
        F = np.r_[F, np.zeros(C.shape[0])]
    solve(K, F, mask, ("offset" if hybrid else "bulk") + str(q), sizes)


if __name__ == "__main__":
    for q in (6, 9):
        run(q, "offset" in sys.argv)
