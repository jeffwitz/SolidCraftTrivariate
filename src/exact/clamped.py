"""Exact shared control encoding and extraction on clamped C0 knot lines."""

from itertools import product
import numpy as np
from gmpy2 import gcd, lcm
from src.exact.bernstein import Q


def primitive(net):
    if net.shape[-1] != 4 or net[..., 3].min() <= 0:
        raise ValueError("positive weights required")
    scale = lcm(*(x.denominator for x in net.flat))
    a = [int(x.numerator * (scale // x.denominator)) for x in net.flat]
    g = gcd(*a)
    if g != 1:
        a = [int(x // g) for x in a]
    return [a[i : i + 4] for i in range(0, len(a), 4)]


def knot(i, n):
    q = Q(i, n)
    return [int(q.numerator), int(q.denominator)]


def knots(degree, n):
    return (
        [[0, 1]] + [knot(i, n) for i in range(n + 1) for _ in range(degree)] + [[1, 1]]
    )


def spans(parent):
    """Extract without interpolation: each interior knot has multiplicity p."""
    degrees = parent["degrees"]
    shape = parent["shape"]
    if len(shape) != 3 or len(degrees) != 3 or min(degrees) < 1:
        raise ValueError("invalid trivariate")
    ns = [(n - 1) // p for n, p in zip(shape, degrees)]
    if (
        min(ns) < 1
        or shape != [n * p + 1 for n, p in zip(ns, degrees)]
        or parent["knots"] != [knots(p, n) for p, n in zip(degrees, ns)]
    ):
        raise ValueError("expected clamped C0 knot lines")
    data = parent["controls"]
    w = data[0][-1]
    if w < 1 or any(len(row) != 4 or row[3] <= 0 for row in data):
        raise ValueError("invalid homogeneous controls")
    net = np.array([[Q(x, w) for x in row] for row in data]).reshape(*shape, 4)
    for index in product(*(range(n) for n in ns)):
        yield (
            index,
            net[tuple(slice(i * p, (i + 1) * p + 1) for i, p in zip(index, degrees))],
        )
