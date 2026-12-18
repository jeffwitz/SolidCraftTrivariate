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
