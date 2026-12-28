"""Full displacement solve with homogeneous roller constraints on the symmetry cuts."""

from study import setup
from recipe import build, eliminate, distribution
from mesh import digest, quadrature
from cvxopt import cholmod, matrix, spmatrix
from pathlib import Path
import numpy as np, scipy.sparse as sp, json, time, sys

LEVELS = {12: (6, 1), 24: (8, 2), 36: (10, 2)}


def factor(A, b):
    d = 1 / np.sqrt(A.diagonal())
    B = sp.diags(d) @ A @ sp.diags(d)
    L = sp.tril(B, format="coo")
    M = spmatrix(L.data, L.row, L.col, size=B.shape)
    ch = cholmod.symbolic(M)
    cholmod.numeric(M, ch)

    def inv(x):
        v = matrix(x)
        cholmod.solve(ch, v)
        return np.asarray(v).ravel()

    y = d * inv(d * b)
    # Deterministic two-sided power iteration on the diagonally scaled operator.
    x = np.random.default_rng(20261226).normal(size=len(b))
    z = x.copy()
    for _ in range(7):
        x = B @ (x / np.linalg.norm(x))
        z = inv(z / np.linalg.norm(z))
    return y, np.linalg.norm(x) * np.linalg.norm(z)


def solve(case, k, q, trial=False):
    t = time.time()
    label = case
    if label == "vary":
        case = "step"
    hashes = lambda: [digest(case + s) for s in (".body.json", ".step")]
    sha = hashes()
    bg, a = (8, 2) if trial else LEVELS[k]
    items, X, nodes = build(case, bg, 0, a, True, k, True, distribution(trial))
    pocket = case == "pocket"
    mult = 4 if pocket else 1
    P, N, keep = eliminate(items, X, "boss", 2, True)
    assert N == 4 * a + 1
    mask = np.zeros(X.shape, bool)
    mask[X[:, 2] == 0] = True
    if pocket:
        for axis in (0, 1):
            mask[X[:, axis] == 0, axis] = True
    else:
        mask[np.isclose(X[:, 1], 0) | np.isclose(X[:, 1], 10), 1] = True
    P = P[:, ~mask[keep].ravel()]
    assert not P[mask.ravel()].nnz
    K, f, volume = setup(items, X, q, True)
    if label == "vary":
        rhs = f.reshape(-1, 3)
        for h, ids, x, corner, pressure, addr in items:
            if pressure:
                shape, ds = quadrature(h.reshape(3, 3, 3, 4), q, (2, 1))
                gain = 0.2 * np.cos(np.pi * (shape @ x[:, 1]) / 10)
                rhs[ids] -= shape.T @ (gain[:, None] * ds)
        assert abs(np.cross(X, rhs).sum(0)[0] + 250 - 200 / np.pi**2) < 1e-5
    A = (P.T @ K @ P).tocsr()
    b = P.T @ f
    y, cond = factor(A, b)
    U = (P @ y).reshape(-1, 3)
    res = np.linalg.norm(A @ y - b) / np.linalg.norm(b)
    assert res < 1e-8
    F = f.reshape(-1, 3)
    reaction = np.where(mask, (K @ U.ravel() - f).reshape(-1, 3), 0)
    force = mult * F[:, 2].sum()
    balance = (reaction + F).sum(0)
    moment = np.cross(X, reaction + F).sum(0)
    assert abs(force + (125 * np.pi if pocket else 50)) < 1e-4
    assert abs(balance).max() < 1e-6 and abs(moment).max() < 1e-5, (balance, moment)
    assert sha == hashes()
    out = dict(
        load=label,
        trial=trial,
        case=case,
        local=k,
        along=a,
        n=bg,
        q=q,
        source=sha,
        rail=N,
        scalar_rows=2 * N,
        free=len(y),
        nnz=A.nnz,
        cells=len(items),
        force=force,
        volume=mult * volume,
        balance=balance.tolist(),
        moment=moment.tolist(),
        scaled_condition_estimate=cond,
        residual=res,
        energy=mult * (f @ U.ravel()) / 2,
        seconds=time.time() - t,
    )
    print(out, flush=True)
    name = f"{label}-{k}-{q}" + ("-strip" if trial == "strip" else "")
    np.savez_compressed(name + ".npz", X=X, U=U)
    Path(name + ".json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    for c in sys.argv[1:]:
        for k, q in [(12, 6), (12, 9), (24, 6), (36, 6)]:
            solve(c, k, q)
