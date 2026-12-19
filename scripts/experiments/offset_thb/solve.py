"""Matched prescribed travel. No station inputs or FEM fields."""

import json
from pathlib import Path
import sys
from time import perf_counter
import numpy as np
import scipy.sparse as sp
from control import inverse
from target import D
from material_intervals import inputs, require, chart, hit
from forms import pairs
from ladder import ladder


def run(tag, K, free, top, base, bulk_n):
    start = perf_counter()
    u = top.astype(float) * D
    rhs = -(K @ u)
    u += inverse(K, free, rhs)
    res = K @ u
    R = res[top].sum()
    rows = res[:bulk_n].reshape(-1, 3)
    bottom = rows[base].sum(0)
    fixed = (rows * (~(free[:bulk_n] | top[:bulk_n])).reshape(-1, 3)).sum(0)
    E = 0.5 * u @ res

    def balance(v):
        return np.linalg.norm(v + [0, 0, R]) / abs(R)

    result = dict(
        free=int(free.sum()),
        prescribed=int(top.sum()),
        screened_upper=int(
            (top[:bulk_n].reshape(-1, 3)[:, 2] & ~free[:bulk_n:3]).sum()
        ),
        reaction=R,
        energy=E,
        base=bottom.tolist(),
        balance=balance(fixed),
        base_imbalance=balance(bottom),
        residual=np.linalg.norm(res[free]) / np.linalg.norm(rhs[free]),
        work_error=abs(2 * E / (D * R) - 1),
        trace=np.max(abs(u[top] / D - 1)),
        solve_s=perf_counter() - start,
    )
    print(tag, result, flush=True)
    np.save(tag, u)
    Path(tag + ".json").write_text(json.dumps(result, allow_nan=False))


def upper_trace(d, s, E):
    # Independently split the flat at every support and bore crossing.
    # On each open X interval the support incidences of the Y ranges
    # below and above the bore are constant, so a midpoint suffices.
    x, y, z = s
    a, b = d.box[0] + np.array([d.radius, -d.radius])
    lo, hi = d.box[1] + np.array([d.radius, -d.radius])
    arcs, events = chart(d.bore, np.unique(y.t))
    edges = np.unique(np.clip(np.r_[a, b, x.t, events], a, b))
    mid = (edges[:-1] + edges[1:]) / 2
    lwr, upr = hit(arcs, mid)
    cap = pairs(sp.csr_matrix(x(mid)), sp.csr_matrix(z(np.full_like(mid, z.t[-1])))) @ E
    spans = (y.t[3:] > lo) & (y.t[:-3] < hi)
    touches = (
        (lwr[:, None] == upr[:, None])
        | (y.t[:-3] < lwr[:, None])
        | (y.t[3:] > upr[:, None])
    )
    return ((cap.T @ (touches & spans)) > 0).ravel()


def solve(q, depth_stage=None):
    d = inputs()[0]
    stages = ladder(d) if depth_stage is None else [depth_stage]
    K, B, C = (sp.load_npz(f"{k}{q}.npz") for k in "KBC")
    f = np.load(f"f{q}.npy")
    for i in reversed(range(len(stages))):
        label = str(i + 1) if depth_stage is None else "Y"
        s, E, coords, P, _ = stages[i]
        ny = len(s[1].c)
        base = np.repeat(coords[:, 1] == s[2].t[0], ny)
        upper = upper_trace(d, s, E)
        require((f[upper] > 0).all() and (f[~upper] == 0).all(), "bad top trace")
        top = np.zeros(K.shape[0], bool)
        top[2::3] = upper
        diag = K.diagonal().reshape(-1, 3).max(1)
        active = (diag > diag.max() * 1e-11) & ~base
        # The free screen cannot erase prescribed normal traces.
        print("screened on platen", int((upper & ~active).sum()), flush=True)
        free = np.repeat(active, 3) & ~top
        print(i + 1, q, free.sum(), K.nnz, diag.min(), flush=True)
        run(f"bulk{label}q{q}", K, free, top, base, K.shape[0])
        run(
            f"offset{label}q{q}",
            sp.bmat([[K, B], [B.T, C]], format="csr"),
            np.r_[free, np.ones(C.shape[0], bool)],
            np.r_[top, np.zeros(C.shape[0], bool)],
            base,
            K.shape[0],
        )
        if i:
            f = (P.T @ f.reshape(-1, ny)).ravel()
            H = sp.kron(P, sp.eye(ny * 3), format="csr")
            K = H.T.tocsr() @ (K @ H)
            K = (K + K.T) * 0.5
            B = H.T.tocsr() @ B


if __name__ == "__main__":
    for q in sys.argv[1:]:
        solve(int(q))
