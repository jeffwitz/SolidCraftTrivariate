"""Shared exact conversion on affine products of simplices, in parameter space."""

from functools import lru_cache
from itertools import product
from math import perm

from sympy import QQ


@lru_cache(None)
def columns(groups, degree):
    # Indices omit the zero vertex in each simplex. A power monomial t^m
    # has coefficient prod (i_j)_{m_j} / (p)_{|m|} (falling factorials).
    if degree < 0 or min(groups) < 1:
        raise ValueError("bad simplex degree")

    def indices(d):
        return [v for v in product(range(degree + 1), repeat=d) if sum(v) <= degree]

    ids = list(product(*(indices(s) for s in groups)))
    out = {}
    for m in ids:
        powers = sum(m, ())
        if sum(powers) > degree:
            continue
        col = []
        for k, idx in enumerate(ids):
            v = QQ.one
            for a, b in zip(m, idx):
                if any(i > j for i, j in zip(a, b)):
                    v = QQ.zero
                    break
                for i, j in zip(a, b):
                    v *= perm(j, i)
                v /= perm(degree, sum(a))
            if v:
                col.append((k, v))
        out[powers] = col
    return tuple(sum(i, ()) for i in ids), out


def extraction(frame, nums, den, groups, degree):
    """Return local index -> (homogeneous weight, sparse rational extraction)."""
    ids, cols = columns(groups, degree)
    axes = den.ring.gens
    if sum(groups) != len(axes) or len(frame) != len(axes) + 1:
        raise ValueError("bad dimension")
    origin, *tips = frame
    change = [
        (t, x + sum(u * (y[i] - x) for y, u in zip(tips, axes)))
        for i, (t, x) in enumerate(zip(axes, origin, strict=True))
    ]

    def convert(f):
        result = [QQ.zero] * len(ids)
        for m, a in f.compose(change).items():
            if m not in cols:
                raise ValueError("excess total degree")
            for k, b in cols[m]:
                result[k] += a * b
        return result

    weights = convert(den)
    if min(weights) <= 0:
        raise ValueError("invalid local weight")
    rows = [{} for _ in ids]
    for j, f in nums.items():
        for k, c in enumerate(convert(f)):
            if c < 0:
                raise ValueError("negative Bernstein coefficient")
            if c:
                rows[k][j] = c / weights[k]
    if any(sum(r.values()) != 1 for r in rows):
        raise ValueError("not a partition")
    return dict(zip(ids, zip(weights, rows)))


def axial_c1(breaks, degree, coordinate):
    """Sparse QQ pieces of clamped univariate B-splines with C1 interior knots."""
    if degree < 0 or len(breaks) < 2 or any(a >= b for a, b in zip(breaks, breaks[1:])):
        raise ValueError("invalid axial spans")
    knots = (
        [breaks[0]] * (degree + 1)
        + [u for u in breaks[1:-1] for _ in range(degree - 1)]
        + [breaks[-1]] * (degree + 1)
    )
    for i in range(len(breaks) - 1):
        span = degree + i * max(0, degree - 1)
        row = {span: coordinate.ring.one}
        for p in range(1, degree + 1):
            new = {}
            for k, f in row.items():
                t = (coordinate - knots[k]) / (knots[k + p] - knots[k])
                new[k] = new.get(k, 0) + t * f
                new[k - 1] = new.get(k - 1, 0) + (1 - t) * f
            row = new
        yield row


def box_coefficients(poly, degrees):
    """Convert a tensor power polynomial exactly in each direction."""
    from math import comb

    terms = dict(poly.items())
    if len(degrees) != len(poly.ring.gens):
        raise ValueError("dimension")
    for axis, n in enumerate(degrees):
        elevated = {}
        for m, value in terms.items():
            j = m[axis]
            if j > n:
                raise ValueError("excess degree")
            for i in range(j, n + 1):
                index = m[:axis] + (i,) + m[axis + 1 :]
                elevated[index] = elevated.get(index, QQ.zero) + value * QQ(
                    comb(i, j), comb(n, j)
                )
        terms = elevated
    return tuple(
        terms.get(m, QQ.zero) for m in product(*(range(d + 1) for d in degrees))
    )
