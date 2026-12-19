"""Prescribed vertical travel using the same trace and bulk masks as the homogeneous U case."""

from pathlib import Path
import sys
import json
import numpy as np
from scipy import sparse as sp
from control import inverse
from skin import TRAVEL, inputs, require
from material_intervals import axes
from sleeves import assemble


def imposed(K, active, base, top, tag):
    z = np.zeros(K.shape[0])
    controlled = np.zeros_like(z, dtype=bool)
    controlled[2 : len(top) * 3 : 3] = top
    require(active[controlled].all(), "missing top coefficient")
    free = active & ~controlled
    z[controlled] = TRAVEL
    rhs = -(K @ z)
    z += inverse(K, free, rhs)
    r = K @ z
    R = r[controlled].sum()
    energy = z @ r / 2
    rows = r[: 3 * len(top)].reshape(-1, 3)
    balance = np.linalg.norm(rows[~active[: rows.size : 3]].sum(0) + [0, 0, R]) / abs(R)
    bottom = rows[base].sum(0)
    actual = np.linalg.norm(bottom + [0, 0, R]) / abs(R)
    out = dict(
        free=int(free.sum()),
        reaction=R,
        energy=energy,
        bottom=bottom.tolist(),
        balance=balance,
        base_only=actual,
        residual=np.linalg.norm(r[free]) / np.linalg.norm(rhs[free]),
        trace=np.max(abs(z[controlled] / TRAVEL - 1)),
        work=abs(2 * energy / (TRAVEL * R) - 1),
    )
    print(tag, out, flush=True)
    np.save(tag, z)
    Path(tag + ".json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


def run(prev, q):
    d, j = inputs()
    s = list(axes(d))
    diag = sp.load_npz(prev / f"K{q}.npz").diagonal().reshape(-1, 3).max(1)
    f = np.load(f"top{q}.npy")
    nz = len(s[2].c)
    base = np.arange(len(f)) % nz == 0
    top = f > 0
    require(np.array_equal(top, np.arange(len(f)) % nz == nz - 1), "trace")
    active = np.repeat((diag > diag.max() * 1e-11) & ~base, 3)
    K = sp.load_npz(f"bulk{q}.npz")
    imposed(K, active, base, top, "bulk" + str(q))
    B, C = assemble(d, s, q)
    K = sp.bmat([[K, B], [B.T, C]], format="csr")
    active = np.r_[active, np.ones(C.shape[0], bool)]
    del B, C
    imposed(K, active, base, top, "band" + str(q))


if __name__ == "__main__":
    for q in (9, 6):
        run(Path(sys.argv[1]), q)
