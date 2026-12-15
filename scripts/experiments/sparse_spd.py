"""LP64 PARDISO for an upper-triangular SPD system, loaded only on demand."""

import ctypes as ct
import numpy as np


def factor(matrix, b, x):
    mkl = ct.CDLL("libmkl_rt.so.3")
    pt = (ct.c_void_p * 64)()
    ip = (ct.c_int * 64)()

    def arg(i):
        return ct.byref(ct.c_int(i))

    mkl.pardisoinit(pt, arg(2), ip)
    ip[1], ip[7], ip[26], ip[34] = 2, 4, 1, 1
    if (
        matrix.indices.dtype != np.int32
        or matrix.indptr.dtype != np.int32
        or matrix.shape != (len(b), len(b))
        or b.shape != x.shape
        or b.ndim != 1
        or not x.flags.writeable
        or not matrix.has_sorted_indices
        or any(
            t.dtype != np.float64 or not t.flags.c_contiguous
            for t in (b, x, matrix.data)
        )
        or not matrix.indices.flags.c_contiguous
        or not matrix.indptr.flags.c_contiguous
    ):
        raise ValueError("PARDISO needs LP64 CSR and contiguous double vectors")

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
