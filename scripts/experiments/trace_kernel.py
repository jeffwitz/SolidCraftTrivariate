"""Sparse independent pivot sets for the experimental floating trace solve."""

import numpy as np
from scipy import sparse
from scipy.linalg import qr


def constraints(jets, n, active, rank_tol, *, spectral=True):
    cols = []
    values = []
    pointers = [0]
    ranks = []
    for i in active:
        a = jets["rows"][i]
        _, r, p = qr(a.T, pivoting=True, mode="economic")
        # Select a well separated numerical range. Resolve the nine
        # tensor trace modes before searching the sorted singular values.
        rank = int((abs(r.diagonal()) > rank_tol).sum())
        if spectral:
            rank = separated_rank(np.linalg.svd(a, compute_uv=False), rank, 9)
        ranks.append(rank)
        m = a[p[:rank]]
        _, _, j = qr(m, pivoting=True, mode="economic")
        for row in np.linalg.solve(m[:, j[:rank]], m):
            keep = abs(row) > 1e-11
            cols.extend(jets["ids"][i, keep])
            values.extend(row[keep])
            pointers.append(len(cols))
    return sparse.csr_matrix(
        (values, cols, pointers), shape=(len(pointers) - 1, n)
    ), np.array(ranks)


def kernel(mat, tol, *, spectral=True):
    # Independent row/column pivots are a diagonal block of the current
    # constraint matrix. Eliminate all its columns by one sparse multiply.
    if spectral:
        mat = independent(mat, tol)
    out = sparse.eye(mat.shape[1], format="csr")
    for step in range(mat.shape[1]):
        mat = mat.tocsr()
        mat.data[abs(mat.data) < tol * 0.001] = 0
        mat.eliminate_zeros()
        size = abs(mat).max(axis=1).toarray().ravel()
        mask = size > tol
        if not np.any(mask):
            return out
        mat = mat[mask]
        size = size[mask]
        idx = abs(mat).argmax(axis=1).A.ravel()
        blocked = np.zeros(mat.shape[1], bool)
        rows = []
        occupied = np.zeros_like(blocked)
        for i in np.lexsort((-size, np.diff(mat.indptr))):
            if blocked[idx[i]]:
                continue
            columns = mat.indices[mat.indptr[i] : mat.indptr[i + 1]]
            if occupied[columns].any():
                continue
            occupied[idx[i]] = True
            rows.append(i)
            blocked[columns] = True
        # The selected rows have disjoint support.
        piv = idx[rows]
        free = np.setdiff1d(np.arange(mat.shape[1]), piv)
        trans = sparse.eye(mat.shape[1], format="csr")[:, free]
        sub = mat[rows][:, free].tocoo()
        val = mat[rows, piv].A.ravel()
        trans = trans + sparse.csr_matrix(
            (-sub.data / val[sub.row], (piv[sub.row], sub.col)), shape=trans.shape
        )
        out = out @ trans
        mat = mat @ trans
    raise ValueError("no independent coefficients")


def separated_rank(s, default, start):
    # The first well-separated tail below the independent residual budget.
    gaps = np.flatnonzero(
        (s[start:] <= 1e-7)
        & (s[start - 1 : -1] >= 1e-9)
        & (s[start - 1 : -1] >= 100 * s[start:])
    )
    return start + int(gaps[0]) if len(gaps) else default


def independent(mat, tol):
    # Bound dense rank discovery to the active patch, preserving sparsity
    # by choosing actual rows, not their dense singular-vector combinations.
    sub = mat[:, np.unique(mat.indices)]
    if not sub.shape[1] or max(sub.shape) > 4096:
        raise ValueError("unresolved or oversized interface network")
    a = sub.toarray()
    singular = np.linalg.svd(a, compute_uv=False)
    if singular[0] == 0:
        return mat[:0]
    relative = singular / singular[0]
    rank = separated_rank(relative, int((relative > tol).sum()), 1)
    _, _, p = qr(a.T, pivoting=True, mode="economic")
    print("network rank", rank, flush=True)
    return mat[np.sort(p[:rank])]
