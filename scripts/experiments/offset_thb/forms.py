"""Sparse XZ pair projection of CSG moments, tensor through depth."""

import json
from pathlib import Path
import sys
from time import perf_counter
import numpy as np
import scipy.sparse as sp
from material_intervals import inputs, domain, require
from bulk import Moments, tensor_blocks, make_blocks
from ladder import ladder, greville


def pairs(A, B):
    """Row-wise sparse tensor product."""
    na, nb = np.diff(A.indptr), np.diff(B.indptr)
    ptr = np.r_[0, np.cumsum(na * nb)]
    r = np.repeat(np.arange(len(na)), na * nb)
    k = np.arange(len(r)) - ptr[r]
    i = A.indptr[r] + k // nb[r]
    j = B.indptr[r] + k % nb[r]
    return sp.csr_matrix(
        (A.data[i] * B.data[j], A.indices[i] * B.shape[1] + B.indices[j], ptr),
        shape=(len(na), A.shape[1] * B.shape[1]),
    )


def project(E, x, z, nz):
    a, b = [
        (getattr(x, attr)[:, None] * nz + getattr(z, attr)).ravel()
        for attr in ("i", "j")
    ]
    P = pairs(E[a], E[b])
    keys, P.indices = np.unique(P.indices, return_inverse=True)
    R = sp.csr_matrix((P.data, P.indices, P.indptr), shape=(len(a), len(keys)))
    return R.T.tocsr(), divmod(keys, E.shape[1])


def matrix(s, E, D, mat):
    x, y, z = [Moments(axis, D[:, k : k + 2]) for axis, k in zip(s, (1, 3, 5))]
    ny, nz = len(s[1].c), len(s[2].c)
    R, (a, b) = project(E, x, z, nz)
    print("plane projection", R.shape, R.nnz, flush=True)
    row = (a[:, None] * ny + y.i).ravel()
    col = (b[:, None] * ny + y.j).ravel()
    # Product ordering is plane pair then Y pair.
    flip = (np.lexsort((a, b)), np.lexsort((y.i, y.j)))
    G = np.empty((len(row), 3, 3))
    for i, j in zip(*np.triu_indices(3)):
        X = sp.csr_matrix(x.get(i == 0, j == 0))
        Z = sp.csr_matrix(z.get(i == 2, j == 2))
        Y = y.get(i == 1, j == 1) * D[:, 0, None]
        v = np.zeros((R.shape[1], Y.shape[1]))
        for start in range(0, len(D), 2048):
            sl = slice(start, start + 2048)
            v += pairs(X[sl], Z[sl]).T @ Y[sl]
        w = R @ v
        G[:, i, j] = w.ravel()
        G[:, j, i] = w[np.ix_(*flip)].ravel()
    n = E.shape[1] * ny
    K = make_blocks(row, col, tensor_blocks(G, mat), n, n)
    return (K + K.T) * 0.5


def patch(K, coords, s, mat, v):
    net = np.empty((len(coords), len(s[1].c), 3))
    net[:, :, 0] = coords[:, 0, None]
    net[:, :, 2] = coords[:, 1, None]
    net[:, :, 1] = greville(s[1])
    spin = np.array([[0, 1, -1], [-1, 0, 1], [1, -1, 0]])
    nu = mat["poisson"]
    u = (net * [-nu, -nu, 1]).ravel()
    energy = abs(u @ (K @ u) / (mat["young_mpa"] * v) - 1)
    rotation = np.linalg.norm(K @ (net @ spin).ravel()) / np.linalg.norm(K @ u)
    require(max(energy, rotation) < 1e-9, "affine patch")
    return dict(patch=energy, rotation=rotation)


def top_integrals(s, E, L):
    # The Y interval may lie wholly outside a basis support: use zero
    # by disjointness, not cancellation of two antiderivative values.
    x, y, z = s
    Y = y.antiderivative()
    lo, hi = L[:, 3, None], L[:, 4, None]
    dy = np.where((lo < y.t[3:]) & (hi > y.t[:-3]), Y(hi[:, 0]) - Y(lo[:, 0]), 0.0)
    xz = pairs(sp.csr_matrix(x(L[:, 1])), sp.csr_matrix(z(L[:, 5])))
    return ((xz @ E).T @ (L[:, 0, None] * dy)).ravel()


def build(q, stage=None):
    now = perf_counter()
    d, j = inputs()
    s, E, c, _, _ = ladder(d)[-1] if stage is None else stage
    D, L, info = domain(d, s, q)
    K = matrix(s, E, D, j["material"])
    info.update(patch(K, c, s, j["material"], info["volume"]))
    info["assembly_s"] = perf_counter() - now
    f = top_integrals(s, E, L)
    np.testing.assert_allclose(f.sum(), info["area"])
    print(q, info, K.shape, K.nnz, flush=True)
    np.save("f" + str(q), f)
    sp.save_npz("K" + str(q), K, compressed=False)
    Path(f"form{q}.json").write_text(json.dumps(info))


if __name__ == "__main__":
    for q in sys.argv[1:]:
        build(int(q))
