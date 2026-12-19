"""Full crossing: area-mean control vs frictionless uniform prescribed travel."""

from pathlib import Path
import json
import sys
import numpy as np
from scipy import sparse as sp
from sparse_spd import Session
from material_intervals import inputs, axes, require
from bands import assemble
from target import D


def inverse(K, mask, f):
    ind = np.flatnonzero(mask)
    A = K[ind][:, ind].tocsr()
    scale = 1 / np.sqrt(A.diagonal())
    P = sp.diags(scale)
    u = np.zeros(len(f))
    with Session() as solver:
        u[ind] = scale * solver.solve(P @ A @ P, scale * f[ind])
    return u


def run(K, f, active, base, tag, old):
    area = f.sum()
    g = np.zeros(K.shape[0])
    g[2 : 3 * len(f) : 3] = f / area
    top = g > 0
    assert active[top].all() and (g >= 0).all()
    data = {}
    for kind in ["M", "U"]:
        if kind == "M":
            # Schur complement of K u - g R = 0, g^T u = d. No prescribed traction.
            mask = active
            v = inverse(K, mask, g)
            R = D / (g @ v)
            u = v * R
            replay = np.linalg.norm(v * (g @ old) / (g @ v) - old) / np.linalg.norm(old)
            require(replay < 1e-8, "failed pressure replay")
            applied = R * g
            res = K @ u - applied
            norm = np.linalg.norm(applied)
        else:
            mask = active & ~top
            u = np.zeros(len(g))
            u[top] = D
            rhs = -(K @ u)
            u += inverse(K, mask, rhs)
            res = K @ u
            R = res[top].sum()
            norm = np.linalg.norm(rhs[mask])
            replay = None
        rows = res[: 3 * len(f)].reshape(-1, 3)
        bottom = rows[base].sum(0)
        fixed = rows[~active[: len(rows) * 3 : 3]].sum(0)
        load = np.array([0, 0, R])
        energy = 0.5 * u @ (K @ u)
        gap = abs(g @ u / D - 1) if kind == "M" else np.max(abs(u[top] / D - 1))
        entry = dict(
            free=int(mask.sum() - (kind == "M")),
            reaction=R,
            mean_pressure=-R / area,
            energy=energy,
            area=area,
            base=bottom.tolist(),
            balance=np.linalg.norm(load + fixed) / abs(R),
            base_imbalance=np.linalg.norm(load + bottom) / abs(R),
            residual=np.linalg.norm(res[mask]) / norm,
            trace=gap,
            mean=g @ u,
            own_replay=replay,
            work_error=abs(2 * energy / (D * R) - 1),
            old_mean=g @ old,
            matched_force_travel=-area * D / R,
        )
        print(kind + tag, entry, flush=True)
        data[kind + tag] = entry
        np.save(kind + tag, u)
    return data


def main(prev, q):
    d, j = inputs()
    s = list(axes(d))
    K = sp.load_npz(prev / f"K{q}.npz")
    f = np.load(prev / f"f{q}.npy")
    diag = K.diagonal().reshape(-1, 3).max(1)
    nz = len(s[2].c)
    base = np.arange(len(f)) % nz == 0
    require(np.array_equal(f > 0, np.arange(len(f)) % nz == nz - 1), "unexpected trace")
    active = np.repeat((diag > diag.max() * 1e-11) & ~base, 3)
    out = {}
    for arm in ["bulk", "offset"]:
        if arm == "offset":
            B, C = assemble(d, s, j["material"], q)
            K = sp.bmat([[K, B], [B.T, C]], format="csr")
            active = np.r_[active, np.ones(C.shape[0], bool)]
            del B, C
        tag = arm + str(q)
        out.update(run(K, f, active, base, tag, np.load(prev / (tag + ".npy"))))
    Path(f"solve{q}.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    for q in (9, 6):
        main(Path(sys.argv[1]), q)
