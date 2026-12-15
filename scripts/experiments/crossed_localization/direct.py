"""Invoke the installed sparse SPD solver on free scalar components."""

from sparse_spd import factor
import numpy as np
from scipy import sparse


def solve(a, f, free):
    mask = np.array(free)
    raw = sparse.csr_matrix(tuple(v.NumPy() for v in a.CSR()), shape=(len(mask),) * 2)
    sub = raw[mask][:, mask]
    # NGSolve's full storage supports a direct symmetry screen.
    diff = sub - sub.T
    assert np.linalg.norm(diff.data) < 1e-10 * np.linalg.norm(sub.data)
    del diff
    upper = sparse.triu(sub, format="csr")
    del sub
    upper.sort_indices()
    b = f.FV().NumPy()[mask].copy()
    x = np.empty_like(b)
    factor(upper, b, x)
    return mask, x
