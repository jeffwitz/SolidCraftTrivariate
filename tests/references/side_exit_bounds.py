"""Independent exact Jacobian audit of saved (1, p, 1) native spans.

Offline test only. No library imports, source sketch, named axes, direction
or assumption that the cut is an extrusion. The weights may depend on the
middle coordinate only. Every bound refers to the original closed unit span.
"""

import csv
from fractions import Fraction
from itertools import product
import json
from math import comb, isqrt
from pathlib import Path
import sys


# Polynomial arrays include the binomial factors of the Bernstein basis.
# Multiplication is ordinary integer convolution in this representation.
def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def derivative(a):
    n = len(a) - 1
    return [(i + 1) * a[i + 1] - (n - i) * a[i] for i in range(n)]


def diff(a, b):
    return [x - y for x, y in zip(a, b, strict=True)]


def cross(a, b):
    return [diff(mul(a[i], b[j]), mul(a[j], b[i])) for i, j in ((1, 2), (2, 0), (0, 1))]


def norm_bound(columns, denominator):
    """Squared Frobenius bound from the convex hull of matrix coefficients."""
    net = zip(*(entry for col in columns for entry in col), strict=True)
    return max(
        Fraction(sum(v * v for v in m), d * d)
        for m, d in zip(net, denominator, strict=True)
    )


def matrix(h, w, i, j):
    # Four times the homogeneous numerator at (i/2, v, j/2), and the
    # first and third partials on the original span, with the same factor.
    def combine(a, b):
        terms = [(a[r] * b[t], h[r, t]) for r, t in h]
        return [
            [sum(c * ctrl[k][idx] for c, ctrl in terms) for idx in range(len(w))]
            for k in range(3)
        ]

    r, t = [2 - i, i], [2 - j, j]
    dr = [mul(x, w) for x in combine([-2, 2], t)]
    dt = [mul(x, w) for x in combine(r, [-2, 2])]
    dv = [
        mul([1, 1], diff(mul(derivative(x), w), mul(x, derivative(w))))
        for x in combine(r, t)
    ]
    return dr, dv, dt


def to_quadratic(samples):
    # Each row is a vector at one of 0, 1/2, 1. Return twice the three
    # Bernstein controls, including the same scale on the denominator.
    return list(
        zip(
            *((2 * a, 4 * b - a - c, 2 * c) for a, b, c in zip(*samples, strict=True)),
            strict=True,
        )
    )


def enclose(h, w):
    # J = A/D. Its entries are bilinear in the two linear coordinates.
    # det A and D adj A are at most quadratic in each: the column for the
    # differentiated linear coordinate is independent of that coordinate.
    d = [4 * x for x in mul(w, w)]
    d3 = mul(d, mul(d, d))
    norm, rows = 0, []
    for i in range(3):
        row = []
        for j in range(3):
            a = matrix(h, w, i, j)
            if i != 1 and j != 1:
                norm = max(norm, norm_bound(a, d))
            adj = [cross(a[k], a[(k + 1) % 3]) for k in (1, 2, 0)]
            det = list(map(sum, zip(*(mul(x, y) for x, y in zip(a[0], adj[0])))))
            row.append(det + [v for col in adj for x in col for v in mul(d, x)])
        rows.append(to_quadratic(row))
    lower, inverse = None, 0
    for col in zip(*rows, strict=True):
        for net in to_quadratic(col):
            n = len(d3)
            det = net[:n]
            if min(det) <= 0:
                raise ValueError("indeterminate determinant")
            bound = min(Fraction(x, 4 * y) for x, y in zip(det, d3, strict=True))
            lower = bound if lower is None else min(lower, bound)
            num = [net[k : k + n] for k in range(n, len(net), n)]
            inverse = max(inverse, norm_bound([num], det))
    return lower, norm * inverse


def verified(h, w, depth=0):
    # Multiplying independent suprema can combine opposite ends of a
    # distorted cell. For a trilinear span only, correlate them on octants.
    # All axes halve together: J_child = J_parent / 2. Hence kappa is
    # unchanged and determinant lower bounds must be multiplied by eight.
    lower, k2 = enclose(h, w)
    if k2 <= 50**2 or len(w) != 2 or depth == 3:
        return lower, k2

    def point(u, v, t):
        # Eight times the homogeneous value at (u,v,t)/2. This common
        # gauge cancels; no floating-point coordinates enter the proof.
        return tuple(
            sum(
                h[i, j][axis][k] * (2 - u, u)[i] * (2 - v, v)[k] * (2 - t, t)[j]
                for i, j, k in product(range(2), repeat=3)
            )
            for axis in range(4)
        )

    grid = {p: point(*p) for p in product(range(3), repeat=3)}
    bounds = []
    for x, y, z in product(range(2), repeat=3):
        sub = {
            (i, j): list(zip(grid[x + i, y, z + j], grid[x + i, y + 1, z + j]))
            for i, j in product(range(2), repeat=2)
        }
        bounds.append(verified(sub, sub[0, 0][3], depth + 1))
    return 8 * min(a for a, _ in bounds), max(b for _, b in bounds)


def spans(parent):
    a, n, b = parent["shape"]
    _, p, _ = degrees = parent["degrees"]
    assert degrees == [1, p, 1] and p > 0 and (n == p + 1 or p == 1)
    for count, degree, knots in zip((a, n, b), degrees, parent["knots"], strict=True):
        k = [Fraction(*x) for x in knots]
        assert len(k) == count + degree + 1
        assert k[: degree + 1] == [k[0]] * (degree + 1)
        assert k[count:] == [k[-1]] * (degree + 1)
        assert all(k[i] < k[i + 1] for i in range(degree, count))
    c = parent["controls"]
    assert len(c) == a * n * b
    for u, v, z in product(range(a - 1), range(n - p), range(b - 1)):
        h = {}
        for i, j in product(range(2), repeat=2):
            points = [c[((u + i) * n + v + k) * b + z + j] for k in range(p + 1)]
            h[i, j] = [
                [x * comb(p, k) for k, x in enumerate(a)]
                for a in zip(*points, strict=True)
            ]
        w = h[0, 0][3]
        assert min(w) > 0 and all(x[3] == w for x in h.values())
        yield verified(h, w)


def check(path):
    part = json.loads(path.read_bytes())
    all_bounds = [pair for p in part["parents"] for pair in spans(p)]
    det = min(x for x, _ in all_bounds)
    k2 = max(x for _, x in all_bounds)
    # Round outwards in thousandths. Check the exact squared bound first.
    assert det > 0 and k2 <= 50**2, (path, float(det), float(k2) ** 0.5)
    low = (det * 1000) // 1
    high = isqrt(k2 * 1000000 // 1) + 1
    return (
        path.name,
        len(all_bounds),
        f"{low // 1000}.{low % 1000:03d}",
        f"{high // 1000}.{high % 1000:03d}",
    )


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) < 2:
        raise SystemExit("Pass one or more native bodies, with assertions enabled.")
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["body", "closed_spans", "det_lower_mm3", "kappa2_upper"])
    for name in sys.argv[1:]:
        out.writerow(check(Path(name)))
