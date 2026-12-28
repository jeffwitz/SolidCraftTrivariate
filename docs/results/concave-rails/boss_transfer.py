"""Candidate replay on the prior periodic, pressure-loaded annular foot."""

from loaded import factor
from recipe import build, eliminate, distribution
from study import setup
from mesh import digest
from pathlib import Path
import numpy as np, scipy.sparse as sp, json, time


def sector(local, trial=True):
    n, g, a, q = 8, 0, 2, 6
    hashes = [digest("boss" + s) for s in (".body.json", ".step")]
    stem = "boss"
    start = time.time()
    pieces, X, nodes = build(stem, n, g, a, True, local, True, distribution(trial))
    K, f, vol = setup(pieces, X, q, True)
    P, N, keep = eliminate(pieces, X, stem, 2, True)
    tags = list(nodes)
    rel = {}
    rhs = []
    cols = []
    coeff = []
    for i, p in enumerate(keep):
        u, j, k = tags[p]
        if u == 4 * a:
            assert nodes[0, j, k] in keep
            target = nodes[0, j, k]
            assert np.max(abs(X[p] - X[target][[1, 0, 2]] * [-1, 1, 1])) < 1e-10
            axes = (1, 0, 2)
            sign = (-1, 1, 1)
        else:
            target = p
            axes = (0, 1, 2)
            sign = (1, 1, 1)
        key = rel.setdefault(target, len(rel))
        for d in range(3):
            rhs.append(3 * i + d)
            cols.append(3 * key + axes[d])
            coeff.append(sign[d])
    P = (
        P @ sp.csr_matrix((coeff, (rhs, cols)), shape=(P.shape[1], 3 * len(rel)))
    ).tocsr()
    A = (P.T @ K @ P).tocsr()
    b = P.T @ f
    y, cond = factor(A, b)
    res = np.linalg.norm(A @ y - b) / np.linalg.norm(b)
    assert res < 1e-8
    U = (P @ y).reshape(-1, 3)
    for u, j, k in nodes:
        if u == 4 * a:
            assert (
                np.max(
                    abs(U[nodes[u, j, k]] - U[nodes[0, j, k]][[1, 0, 2]] * [-1, 1, 1])
                )
                < 1e-11
            )

    prefix = f"boss-{local}-6" + ("-strip" if trial == "strip" else "")
    cfg = dict(
        case=stem,
        trial=trial,
        source=hashes,
        n=n,
        local=local,
        along=a,
        q=q,
        free=len(y),
        nnz=A.nnz,
        cells=len(pieces),
        scalar_rows=2 * N,
        scaled_condition_estimate=cond,
        volume=4 * vol,
        force=4 * f.reshape(-1, 3)[:, 2].sum(),
        residual=res,
        energy=2 * f @ U.ravel(),
        seconds=time.time() - start,
    )
    assert abs(cfg["force"] + 75 * np.pi) < 1e-5
    assert hashes == [digest("boss" + s) for s in (".body.json", ".step")]
    print(cfg, flush=True)
    np.savez_compressed(prefix + ".npz", X=X, U=U)
    Path(prefix + ".json").write_text(json.dumps(cfg, indent=2))


if __name__ == "__main__":
    for m in (16, 20):
        sector(m)
