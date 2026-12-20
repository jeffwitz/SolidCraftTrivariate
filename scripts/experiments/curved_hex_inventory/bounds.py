"""Local sufficient proofs, all decisions on rational data (no stress inputs)."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt, prod

import numpy as np
import sympy as sp

CAPS = (20, 50, 100)
PLANS = sorted(
    (n for n in product((1, 2, 4, 8, 16), repeat=3) if prod(n) <= 64),
    key=lambda n: (prod(n), n),
)


def invert(a):
    exact = sp.Matrix(a.tolist()).inv().tolist()
    return np.vectorize(Q, otypes=[object])(np.array(exact, dtype=object))


def corners(net, scale):
    """One-sided quotient derivatives on the source; scale to child coordinates."""
    for bits in product(range(2), repeat=3):
        at = tuple(-s for s in bits)
        p = net[at]
        j = []
        for k, s in enumerate(bits):
            b = list(at)
            b[k] += 1 - 2 * s
            d = (net[tuple(b)] - p) * ((1 - 2 * s) * (net.shape[k] - 1))
            j.append((p[3] * d[:3] - d[3] * p[:3]) * (scale[k] / (p[3] ** 2)))
        yield np.array(j, dtype=object).T


def residual_box(net, b, scale):
    """Enclose B J-I, using convexity after projecting homogeneous derivatives."""
    w = net[..., 3].ravel()
    if min(w) <= 0:
        raise ValueError("nonpositive homogeneous weight")
    lo, hi = min(w), max(w)
    out = np.empty((3, 3), dtype=object)
    points = net[..., :3] @ b.T
    x = points.reshape(-1, 3) / w[:, None]
    for k in range(3):
        dx = np.diff(points, axis=k).reshape(-1, 3)
        dw = np.diff(net[..., 3], axis=k).ravel()
        for i in range(3):
            # Extremal coordinates of projected F suffice, even for mixed-sign dW.
            v = [
                p - t * y
                for y in (min(x[:, i]), max(x[:, i]))
                for p, t in zip(dx[:, i], dw)
            ]
            factor = (net.shape[k] - 1) * scale[k]
            out[i, k] = max(
                abs(factor * z / q - int(i == k))
                for z in (min(v), max(v))
                for q in (lo, hi)
            )
    return out


def root_up(q):
    # Directed rational rounding, never used to turn uncertainty into a pass.
    m = 10**8
    r = isqrt(q.numerator * m * m // q.denominator)
    return Q(r + int(r * r * q.denominator < q.numerator * m * m), m)


def squared_lengths(a):
    return (a * a).sum(axis=0)


def evidence(net, scale, full):
    js = list(corners(net, scale))
    # An average of rational corner derivatives is only a preconditioner.
    a = sum(js) / len(js)
    lower = np.full((3, 3), Q(0), dtype=object)
    if full:
        for j in js:
            witness = np.outer(squared_lengths(j), squared_lengths(invert(j).T))
            lower = np.maximum(lower, witness)
    try:
        b = invert(a)
    except sp.matrices.exceptions.NonInvertibleMatrixError:
        return lower, []
    error = residual_box(net, b, scale) ** 2
    sa, sb = squared_lengths(a), squared_lengths(b.T)
    bounds = []
    for n in PLANS:
        sq = [v * v for v in n]
        e = root_up(sum(error[i, k] * sq[i] / sq[k] for i, k in np.ndindex(3, 3)))
        if e < 1:
            cond = root_up(sum(sa / sq) * sum(sb * sq)) * (1 + e) / (1 - e)
            bounds.append((n, cond))
    return lower, bounds


def classify(net, kind, scale, full):
    if kind != "regular":
        return {cap: dict(action="singular" if full else "unknown") for cap in CAPS}
    lower, upper = evidence(net, scale, full)
    # A single corner can obstruct every diagonal rescaling. More generally
    # each budgeted plan may have a different witness.
    angle2 = max(lower.diagonal())
    budget2 = min(
        max(lower[i, k] * n[k] ** 2 / n[i] ** 2 for i, k in np.ndindex(3, 3))
        for n in PLANS
    )
    result = {}
    for cap in CAPS:
        candidate = next(((n, q) for n, q in upper if q <= cap), None)
        if candidate:
            n, q = candidate
            if budget2 > cap**2:
                raise ArithmeticError("conflicting proofs")
            result[cap] = dict(
                action="keep" if prod(n) == 1 else "split", n=n, bound=str(q)
            )
        elif budget2 > cap**2:
            result[cap] = dict(
                action="repair",
                reason="angle" if angle2 > cap**2 else "budget",
                lower2=str(angle2 if angle2 > cap**2 else budget2),
            )
        else:
            result[cap] = dict(action="unknown")
    return result
