"""Two-level Galerkin experiment on constrained physical THB coefficients."""

import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree
from sparse_spd import Cholesky, PortablePilot


def transfer(frame, sites, trans, raw, M, F, scales, threshold, ratio, ext, support, constraints):
    # The untruncated parent coefficients of each retained THB function.
    # After refinement a coarse coefficient needs both retained levels.
    H = sparse.vstack(raw, format="csr")
    points = np.indices(frame["n"] + 2).reshape(3, -1).T - 0.5
    coarse = [(op @ H, idx) for op, idx in trans]
    coverage, loads = support(frame, M, F, coarse, scales)
    E = constraints(points, coverage, loads, threshold)
    free = (sites[:, 2] >= 0) & (ratio >= threshold)
    strong = (points[:, 2] >= 0) & (coverage >= threshold)
    T = (H[free] @ E).tocsr()
    # Restrict to independent fine coefficients and impose the *fine*
    # extrapolations. Check the clamp-compatible physical affine mode.
    lifted = ext @ T
    pairs = np.flatnonzero(sites[:, 2] < 0)
    if (lifted[pairs] + lifted[pairs + 1]).nnz or not np.allclose(
        T @ points[strong, 2], sites[free, 2], rtol=0, atol=1e-10
    ):
        raise ValueError("two-level transfer lost clamp or affine reproduction")
    if T.shape[1] >= T.shape[0] or np.any(T.getnnz(axis=0) == 0):
        raise ValueError("no independent coarse correction")
    return T, free


def blocks(A, sites, ratio):
    # Cover all nodes by macro boxes. Enlarge patches near cut supports.
    # Each principal block includes all three components after extension.
    _, ids = np.unique(np.floor(sites).astype(int), axis=0, return_inverse=True)
    order = np.argsort(ids, kind="stable")
    bins = np.split(order, np.flatnonzero(np.diff(ids[order])) + 1)
    groups = [b[i : i + 8] for b in bins for i in range(0, len(b), 8)]
    tree = cKDTree(sites)
    patches = []
    for group in groups:
        if np.min(ratio[group]) < 0.25:
            near = tree.query(sites[group].mean(0), k=min(len(sites), 16))[1]
            group = np.union1d(near, group)
        patches.append((3 * group[:, None] + np.arange(3)).ravel())
    # Batched local principal solves. Every component has positive overlap.
    indices = np.concatenate(patches)
    count = np.bincount(indices, minlength=A.shape[0])
    rows, cols, values = [], [], []
    for k in sorted(set(map(len, patches))):
        x = np.stack([p for p in patches if len(p) == k])
        for batch in np.array_split(x, 1 + len(x) // 512):
            i, j = np.broadcast_arrays(batch[:, :, None], batch[:, None, :])
            a = A[i.ravel(), j.ravel()].A1.reshape(i.shape)
            L = np.linalg.cholesky(a)
            inv = np.linalg.inv(L)
            mat = inv.transpose(0, 2, 1) @ inv
            rows.append(i.ravel())
            cols.append(j.ravel())
            values.append((mat / np.sqrt(count[i] * count[j])).ravel())
    return sparse.csr_matrix(
        (np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))), shape=A.shape
    )


class TwoLevel:
    def __init__(self, A, T, sites, ratio, mode):
        self.T = T
        self.S = blocks(A, sites, ratio)
        C = T.T @ (A @ T)
        C = (C + C.T) * 0.5
        if mode == "scipy":
            self.factor = PortablePilot(C)
        else:
            upper = sparse.triu(C, format="csr")
            upper.sum_duplicates()
            self.factor = Cholesky()
            try:
                self.factor.factorize(upper)
            except Exception:
                self.factor.close()
                raise
        print("THB Galerkin coarse components", C.shape[0], flush=True)

    def solve(self, rhs, *, refine=False):
        coarse = self.factor.solve(self.T.T @ rhs, refine=False)
        return self.T @ coarse + self.S @ rhs

    def close(self):
        self.factor.close()
