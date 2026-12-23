"""Independent checks of the requested axial deformation, not an editor.

Read the certified source only. No materialized substitute for a refusal.
All inequalities use rational Bernstein enclosures on closed unit spans.
"""

from collections import Counter
from fractions import Fraction as Q
from math import comb, gcd
import numpy as np


def scales(shape):
    n, m = shape
    return np.array(
        [[comb(n - 1, i) * comb(m - 1, j) for j in range(m)] for i in range(n)],
        dtype=object,
    )


def prod(a, b):
    # Store coefficients multiplied by their binomial factors. Products
    # then use ordinary two-dimensional convolution, without division.
    if a.size > b.size:
        a, b = b, a
    h, w = b.shape
    c = np.zeros((a.shape[0] + h - 1, a.shape[1] + w - 1), dtype=object)
    for (i, j), v in np.ndenumerate(a):
        if v:
            c[i : i + h, j : j + w] += v * b
    return c


def derivative(a, axis):
    b = np.moveaxis(a, axis, 0)
    d = len(b) - 1
    return np.moveaxis(
        np.asarray(
            [(i + 1) * b[i + 1] - (d - i) * b[i] for i in range(d)], dtype=object
        ),
        0,
        axis,
    )


def positive(poly):
    # The binomial multipliers are positive. No change of coordinates,
    # numerical tolerance or sampling in an inconclusive case.
    if min(poly.flat) <= 0:
        raise ArithmeticError("strict Bernstein enclosure unavailable")


def regular(net, speed, k):
    assert speed > 0 and k > 1 and min(net[:, :, 2].flat) > 0
    factors = scales(net.shape[:2])
    x, y, w = [net[:, :, j] * factors for j in range(3)]

    def col(axis, numerator):
        delta = prod(w, derivative(numerator, axis)) - prod(
            numerator, derivative(w, axis)
        )
        return prod(delta, np.ones((2, 1) if axis == 0 else (1, 2), dtype=object))

    a, b, c, d = [col(axis, ij) for axis in (0, 1) for ij in (x, y)]
    f = sum(prod(g, g) for g in (a, b, c, d))
    det = prod(a, d) - prod(b, c)
    w2 = prod(w, w)
    w4 = prod(w2, w2)
    s = speed**2
    # For B=W² J_plane, F=||B||_F² and D=det B. Enclose κ+1/κ,
    # σ_max²/speed² and speed²/σ_min² using Frobenius upper bounds.
    for poly in (
        det,
        (k * k + 1) * det - k * f,
        k * k * s * w4 - f,
        k * k * prod(det, det) - s * prod(w4, f),
    ):
        positive(poly)


def check(parent, h, k):
    m, n, nz = parent["shape"]
    p, q, r = parent["degrees"]
    assert r == 1 and h > 0
    for d, knots, size in zip((p, q, r), parent["knots"], (m, n, nz), strict=True):
        vals = [Q(*v) for v in knots]
        mult = Counter(vals)
        assert vals == sorted(vals) and len(vals) == size + d + 1
        assert min(mult) == 0 and max(mult) == 1 and mult[0] == mult[1] == d + 1
        assert all(mult[v] == d for v in mult if 0 < v < 1)
    net = np.asarray(parent["controls"], dtype=object).reshape(m, n, nz, 4)
    ratio = (h + 1) / h
    common = 0
    magnitude = 0
    for iz in range(nz):
        t = Q(iz, nz - 1)
        assert Q(*parent["knots"][2][iz + 1]) == t
        for i, j in np.ndindex(m, n):
            x, y, z, w = net[i, j, iz]
            assert [x, y, z, w] == [
                net[i, j, 0, 0],
                net[i, j, 0, 1],
                w * t * h,
                net[i, j, 0, 3],
            ] and w > 0
            # Bound exact storage under the requested uniform axial scale.
            for v in (
                x * ratio.denominator,
                y * ratio.denominator,
                z * ratio.numerator,
                w * ratio.denominator,
            ):
                common = gcd(common, v)
                magnitude = max(magnitude, abs(v))
    assert magnitude // common < 2**63
    cells = 0
    for i in range(0, m - 1, p):
        for j in range(0, n - 1, q):
            xyw = net[i : i + p + 1, j : j + q + 1, 0][:, :, [0, 1, 3]]
            regular(xyw, (h + 1) / (nz - 1), k)
            cells += nz - 1
    return cells


def control():
    square = np.array([[[0, 0, 1], [0, 1, 1]], [[1, 0, 1], [1, 1, 1]]], dtype=object)
    regular(square, Q(1), 50)
    for net, speed in [(square[::-1], Q(1)), (square, Q(100)), (square, Q(1, 100))]:
        try:
            regular(net, speed, 50)
        except ArithmeticError:
            continue
        raise AssertionError("failed control was accepted")
