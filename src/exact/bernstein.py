"""Shared offline exact Bernstein operators on arrays of GMP rationals.

The first axis is the Bernstein index. Numeric arrays are not proof inputs.
No approximation thresholds or sampling decisions live here.
"""

from functools import lru_cache
from math import comb
import numpy as np
from gmpy2 import mpq as Q, isqrt


def basis(n, t):
    return np.array(
        [comb(n, i) * t**i * (1 - t) ** (n - i) for i in range(n + 1)], dtype=object
    )


def value(row, t):
    return np.tensordot(basis(len(row) - 1, t), row, axes=1)


def split(row, t=Q(1, 2)):
    a, b = [], []
    for _ in range(len(row)):
        a.append(row[0])
        b.append(row[-1])
        row = (1 - t) * row[:-1] + t * row[1:]
    return np.array(a), np.array(b[::-1])


def restrict(row, a, b):
    if a > b:
        return restrict(row, b, a)[::-1]
    if not 0 <= a < b <= 1:
        raise ValueError("invalid restriction")
    x = row if b == 1 else split(row, b)[0]
    return x if a == 0 else split(x, Q(a) / b)[1]


def derivative(row):
    return (len(row) - 1) * np.diff(row, axis=0)


def elevate(row, d):
    if len(row) > d + 1:
        raise ValueError("not elevation")
    while len(row) <= d:
        n = len(row)
        f = np.array([Q(i, n) for i in range(1, n)]).reshape(
            (-1,) + (1,) * (row.ndim - 1)
        )
        row = np.concatenate((row[:1], f * row[:-1] + (1 - f) * row[1:], row[-1:]))
    return row


@lru_cache(None)
def binomials(n):
    return np.array([Q(comb(n, k)) for k in range(n + 1)])


def mul(a, b):
    m, n = len(a) - 1, len(b) - 1
    return np.convolve(a * binomials(m), b * binomials(n)) / binomials(m + n)


def dot(a, b):
    return sum(mul(u, v) for u, v in zip(a.T, b.T))


def cross(a, b):
    return mul(a[:, 0], b[:, 1]) - mul(a[:, 1], b[:, 0])


@lru_cache(None)
def interpolation(d):
    # Inverse of the equispaced Bernstein value matrix in rational arithmetic.
    a = np.stack([basis(d, Q(i, d)) for i in range(d + 1)])
    b = np.eye(d + 1, dtype=object) * Q(1)
    for i in range(d + 1):
        c = a[i, i]
        a[i] /= c
        b[i] /= c
        for j in range(d + 1):
            if i != j:
                c = a[j, i]
                a[j] -= c * a[i]
                b[j] -= c * b[i]
    return b


def unit(v, bits=40):
    """Deterministic rational proposal. No assumption of exact unit length."""
    s = v @ v
    if not s:
        raise ValueError("zero direction")
    scale = 1 << bits
    return np.array(
        [Q((1 if x >= 0 else -1) * isqrt((x * x * scale**2) // s), scale) for x in v]
    )


def positive(row, budget):
    if min(row) > 0:
        return True
    if row[0] <= 0 or row[-1] <= 0 or not budget:
        return False
    return all(positive(r, budget - 1) for r in split(row))


def align(*rows):
    n = max(len(r) for r in rows) - 1
    return tuple(elevate(r, n) for r in rows)


def compose(f, x):
    """Polynomial (possibly vector-valued) at a scalar Bernstein polynomial."""
    m = len(x) - 1
    n = len(f) - 1

    if not n:
        return np.array(f)
    y = np.array([Q(1)])
    out = np.zeros((n * m + 1, n + 1), dtype=object)
    p = [y]
    for i in range(n):
        p.append(mul(p[-1], 1 - x))
    for i in range(n + 1):
        out[:, i] = mul(y, p[n - i]) * comb(n, i)
        if i < n:
            y = mul(y, x)
    return out @ f


def binet(f, x):
    """Exact scalar graph lift over a tensor strip linear in its second direction."""
    n = len(f) - 1
    degree = (len(x) - 1) * n
    return (
        np.stack(
            [
                compose(f, (1 - Q(j, n)) * x[:, 0] + Q(j, n) * x[:, 1])
                for j in range(n + 1)
            ],
            axis=1,
        ).reshape(degree + 1, n + 1)
        @ interpolation(n).T
    )


def tensor_degree(a, axis, degree):
    return np.moveaxis(elevate(np.moveaxis(a, axis, 0), degree), 0, axis)
