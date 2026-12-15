"""Invoke the installed sparse SPD solver on free scalar components."""

import ctypes as ct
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


def factor(matrix, b, x):
    mkl = ct.CDLL("libmkl_rt.so.3")
    pt = (ct.c_void_p * 64)()
    ip = (ct.c_int * 64)()

    def arg(i):
        return ct.byref(ct.c_int(i))

    mkl.pardisoinit(pt, arg(2), ip)
    ip[1], ip[7], ip[26], ip[34] = 2, 4, 1, 1
    assert matrix.indices.dtype == matrix.indptr.dtype == np.int32

    def ptr(v):
        return ct.c_void_p(v.ctypes.data)

    err = ct.c_int()
    for phase in (13, -1):
        mkl.pardiso(
            pt,
            arg(1),
            arg(1),
            arg(2),
            arg(phase),
            arg(len(b)),
            ptr(matrix.data),
            ptr(matrix.indptr),
            ptr(matrix.indices),
            arg(0),
            arg(1),
            ip,
            arg(0),
            ptr(b),
            ptr(x),
            ct.byref(err),
        )
        if err.value:
            raise RuntimeError(f"PARDISO {phase} code {err.value}")
