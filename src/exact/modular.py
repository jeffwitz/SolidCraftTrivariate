"""Good-prime images for offline *lower* rank bounds on rational matrices.

No assertions of equality from agreement of images. All matrix products
on reduced residues use int64: up to one million summands at p <= 2^21.
"""

from functools import lru_cache
import numpy as np
from gmpy2 import is_prime
from .bernstein import Q, basis


@lru_cache(None)
def inverses(p):
    if not 2 < p <= 2**21 or not is_prime(p):
        raise ValueError("unsupported modulus")
    # inv(r) = -floor(p/r) inv(p mod r) modulo p
    t = [0, 1]
    for r in range(2, p):
        t.append(-(p // r) * t[p % r] % p)
    return np.array(t, np.int64)


def reciprocal(x, p):
    if not p:
        if np.any(x == 0):
            raise ZeroDivisionError("zero denominator")
        return 1 / x
    y = inverses(p)[x % p]
    if not np.all(y):
        raise ZeroDivisionError("bad reduction")
    return y


def image(a, p):
    if not p:
        return a.astype(float)
    inv = inverses(p)

    def reduce(x):
        if isinstance(x, (float, np.floating)):
            raise TypeError("not rational")
        k = int(inv[int(x.denominator % p)])
        if not k:
            raise ZeroDivisionError("bad denominator")
        return int(x.numerator % p) * k % p

    return np.fromiter((reduce(v) for v in a.flat), np.int64, a.size).reshape(a.shape)


def dyadic(a, p):
    # Only for the small prescribed reference extraction tables, never
    # rounding general coefficients (integer arithmetic after scaling).
    n = np.ldexp(a, 24)
    if not np.array_equal(n, np.rint(n)) or np.max(abs(n)) >= 2**40:
        raise ValueError("not a small dyadic")
    return n.astype(np.int64) % p * pow(2, -24, p) % p


def mod(a, p):
    return a % p if p else a


def inv3(a, p):
    if not p:
        return np.linalg.inv(a)
    c = np.cross(a[..., [1, 2, 0], :], a[..., [2, 0, 1], :]) % p
    d = (a[..., 0, :] * c[..., 0, :]).sum(-1) % p
    return c.swapaxes(-1, -2) * reciprocal(d, p)[..., None, None] % p


@lru_cache(None)
def line(n, i, d, p):
    v = basis(n, Q(i, d))
    g = v * 0
    if n:
        b = basis(n - 1, Q(i, d)) * n
        g[1:] += b
        g[:-1] -= b
    return image(np.stack((v, g)), p)


def tensor(powers, grid, d, p):
    """Values and first partials at integer vectors divided by d."""
    table = None
    for k, n in enumerate(powers):
        rows = np.stack([line(n, int(i), d, p) for i in grid[:, k]], axis=1)
        q = rows[[int(j == k + 1) for j in range(len(powers) + 1)]]
        if table is None:
            table = q
        else:
            table = (table[:, :, :, None] * q[:, :, None, :] % p).reshape(
                *q.shape[:2], -1
            )
    return table


def independent(a, p):
    """Boolean mask of independent *original* rows in input order."""
    a = a % p
    keep = np.zeros(len(a), bool)
    inv = inverses(p)
    for i, r in enumerate(a):
        nz = np.flatnonzero(r)
        if len(nz):
            keep[i] = True
            j = nz[0]
            b = a[i + 1 :]
            b[:] = (b - b[:, j, None] * (r * inv[r[j]] % p)) % p
    return keep


def pivots(a, p, library, verbose=False):
    """Return original rows and columns of an invertible submatrix."""
    from ctypes import CDLL, c_int, c_void_p

    work = a.tocsr(copy=True)
    work.sum_duplicates()
    work.sort_indices()
    if work.dtype.kind != "i" or work.nnz >= 2**31 or max(work.shape) >= 2**31:
        raise ValueError("small signed integer CSR required")
    work.data %= p
    work.eliminate_zeros()
    rows, cols, data = [
        np.ascontiguousarray(v, np.int32)
        for v in (work.indptr, work.indices, work.data)
    ]
    out = np.empty((min(work.shape), 2), np.int32)
    inv = inverses(p)
    f = CDLL(str(library)).pivots
    f.argtypes = [
        c_int,
        c_int,
        c_void_p,
        c_void_p,
        c_void_p,
        c_int,
        c_void_p,
        c_void_p,
        c_int,
    ]
    f.restype = c_int
    rank = f(
        *work.shape,
        rows.ctypes.data,
        cols.ctypes.data,
        data.ctypes.data,
        p,
        inv.ctypes.data,
        out.ctypes.data,
        verbose,
    )
    if rank == -1:
        raise ArithmeticError("invalid CSR or pivot")
    if rank < 0:
        raise MemoryError(f"partial rank {-rank - 2}")
    if any(len(set(ix)) != rank for ix in out[:rank].T):
        raise ArithmeticError("reused pivot")
    return out[:rank]
