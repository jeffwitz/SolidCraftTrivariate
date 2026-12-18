"""Independent exact spot check by explicit chain rule at a face point.

The full-domain proof is the polynomial construction. This tests orientation,
control conventions and round-trip of the stored physical coefficients.
"""

from fractions import Fraction as F
from math import comb, factorial
from collections import defaultdict
from itertools import product
import csv


def basis(i, x, n=3):
    if i < 0 or i > n:
        return F(0)
    return comb(n, i) * x**i * (1 - x) ** (n - i)


def dotted(i, x):
    return 3 * (basis(i - 1, x, 2) - basis(i, x, 2))


def shape(n, uvw):
    x, y, z = uvw
    if n == 64:
        for ijk in product(range(4), repeat=3):
            v = [basis(i, t) for i, t in zip(ijk, uvw)]
            yield [v[0] * v[1] * v[2]] + [
                dotted(ijk[i], uvw[i]) * v[i - 2] * v[i - 1] for i in range(3)
            ]
        return
    assert n == 40

    def tri(a, b, c):
        if min(a, b, c) < 0:
            return F(0)
        coef = factorial(a + b + c) // (factorial(a) * factorial(b) * factorial(c))
        return coef * (1 - x) ** a * (x - y) ** b * y**c

    for i in range(4):
        for j in range(i + 1):
            a, b, c = 3 - i, i - j, j
            v = tri(a, b, c)
            dx = 3 * (tri(a, b - 1, c) - tri(a - 1, b, c))
            dy = 3 * (tri(a, b, c - 1) - tri(a, b - 1, c))
            for k in range(4):
                w = basis(k, z)
                yield [w * v, w * dx, w * dy, v * dotted(k, z)]


def gradient(rows, points, field, axis, high, right):
    u, v = F(2, 5), F(3, 7)
    pos = [u, v]
    pos.insert(axis, F(high))
    if len(rows) == 40:
        if right:
            u = 1 - u
        pos = [1, u, v] if not axis else [u, u if high != right else F(0), v]
    # Four columns of geometry and one generic rational test field.
    a = [[F(0)] * 5 for _ in range(4)]
    for row, d in zip(rows, shape(len(rows), pos), strict=True):
        if not any(d):
            continue
        q = [sum(t * points[k][j] for k, t in row.items()) for j in range(4)]
        q.append(sum(t * points[k][3] * field[k] for k, t in row.items()))
        for i, v in enumerate(d):
            if v:
                for j, c in enumerate(q):
                    a[i][j] += v * c
    x = [v / a[0][3] for v in a[0]]
    m = [[row[j] - x[j] * row[3] for j in (0, 1, 2, 4)] for row in a[1:]]
    for k in range(3):
        i = next(i for i in range(k, 3) if m[i][k])
        m[k], m[i] = m[i], m[k]
        m[k] = [v / m[k][k] for v in m[k]]
        for i in range(3):
            if i != k:
                m[i] = [v - m[i][k] * w for v, w in zip(m[i], m[k])]
    return x, [r[3] for r in m]


def check(path, pts, cells, orders, right):
    lift = defaultdict(dict)
    with path.open() as stream:
        for r in csv.DictReader(stream):
            i, j = int(r["dependent"]), int(r["free"])
            assert j not in lift[i]
            lift[i][j] = F(r["factor"])
    from random import Random

    rng = Random(4718)
    field = {
        i: F(rng.randrange(-1024, 1024), 127) for i in sorted(pts.keys() - lift.keys())
    }
    for i, r in lift.items():
        assert sum(r.values()) == 1 and max(map(abs, r.values())) <= 1
        assert not lift.keys() & r.keys()
        for d in range(3):
            assert (
                sum(v * pts[j][d] / pts[j][3] for j, v in r.items())
                == pts[i][d] / pts[i][3]
            )
        field[i] = sum(w * field[j] for j, w in r.items())
    for (i, j, d), o in orders.items():
        if o:
            continue
        assert gradient(cells[i], pts, field, d, True, i in right) == gradient(
            cells[j], pts, field, d, False, j in right
        )
    print("independent pointwise chain rule and affine readback passed")
