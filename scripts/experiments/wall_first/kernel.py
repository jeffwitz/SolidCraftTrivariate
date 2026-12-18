"""Sparse integer linear forms on the existing homogeneous control columns."""

from collections import defaultdict
from fractions import Fraction as F
from math import comb, gcd, lcm
from functools import lru_cache


def add(a, b, m=1):
    for i, v in b.items():
        x = a.get(i, 0) + m * v
        if x:
            a[i] = x
        else:
            a.pop(i, None)
    return a


def primitive(row):
    if not row:
        return {}
    g = gcd(*row.values())
    return {i: v // g for i, v in row.items()} if g > 1 else row


def integral(row):
    scale = lcm(*(x.denominator for x in row.values()))
    return primitive({i: int(x * scale) for i, x in row.items() if x})


def reduce_row(row, pivots):
    while row:
        i = min(row)
        if i not in pivots:
            break
        p = pivots[i]
        g = gcd(p[i], row[i])
        a, b = p[i] // g, row[i] // g
        row = primitive(add({j: a * v for j, v in row.items()}, p, -b))
    return row


def insert(row, pivots):
    r = reduce_row(primitive(row), pivots)
    if r:
        pivots[min(r)] = r
    return bool(r)


def prolongation(pivots):
    result = {}
    for i, row in sorted(pivots.items(), reverse=True):
        r = {}
        for j, v in row.items():
            if j != i:
                add(r, result.get(j, {j: 1}), -F(v, row[i]))
        result[i] = r
    return result


def apply(row, result):
    out = {}
    for i, v in row.items():
        add(out, result.get(i, {i: 1}), v)
    return out


def trace(rows, axis, high, right):
    # Return the two-variable trace and one independent transverse jet.
    if len(rows) == 64:
        step = (16, 4, 1)[axis]
        ids = [k for k in range(64) if k // step % 4 == 3 * high]
        return (
            [rows[i] for i in ids],
            [rows[i + (-step if high else step)] for i in ids],
            3,
        )
    assert len(rows) == 40 and axis < 2
    # Barycentric vertices: apex A, opposite edge BC. Use a constant
    # direction from the first edge vertex to the opposite vertex.
    if axis == 0:
        assert high != right
        first, last, other = 1, 2, 0
    elif high != right:
        first, last, other = 0, 2, 1
    else:
        first, last, other = 0, 1, 2
    if right:
        first, last = last, first

    def row(j, h, z):
        bary = [0, 0, 0]
        bary[first] = 3 - j - h
        bary[last] = j
        bary[other] = h
        i = 3 - bary[0]
        return rows[4 * (i * (i + 1) // 2 + bary[2]) + z]

    face = [row(j, 0, z) for j in range(4) for z in range(4)]
    inward = [
        add(row(j, 1, z).copy(), row(j, 0, z), -1) for j in range(3) for z in range(4)
    ]
    return face, inward, 2


@lru_cache(None)
def power(degree, i):
    return [
        (k, comb(degree, k) * comb(k, i) * (-1) ** (k - i))
        for k in range(i, degree + 1)
    ]


def surface(rows, n):
    poly = defaultdict(dict)
    for i, row in enumerate(rows):
        for a, x in power(n, i // 4):
            for b, y in power(3, i % 4):
                add(poly[a, b], row, x * y)
    return {k: v for k, v in poly.items() if v}


def derivative(poly, d):
    return {
        (a - (d == 0), b - (d == 1)): {i: w * (a, b)[d] for i, w in row.items()}
        for (a, b), row in poly.items()
        if (a, b)[d]
    }


def product(p, q):
    r = defaultdict(int)
    for (a, b), x in p.items():
        for (c, d), y in q.items():
            r[a + c, b + d] += x * y
    return {k: v for k, v in r.items() if v}


def determinants(rows):
    # Four columns of geometry. Form all row minors by exterior product.
    minors = {0: {(0, 0): 1}}
    for d in range(4):
        out = defaultdict(dict)
        for mask, p in minors.items():
            for i, row in enumerate(rows):
                if mask >> i & 1:
                    continue
                sign = (-1) ** ((mask >> (i + 1)).bit_count())
                add(out[mask | 1 << i], product(p, row[d]), sign)
        minors = out
    return minors


def minors(forms, points):
    # Scale each WHOLE row, geometry and field together, to integers.
    xyz = []
    scaled = []
    for form in forms:
        m = [{} for _ in range(4)]
        for key, row in form.items():
            for d in range(4):
                v = sum(t * points[i][d] for i, t in row.items())
                if v:
                    m[d][key] = v
        scale = lcm(
            *(v.denominator for r in list(form.values()) + m for v in r.values())
        )

        def integer(r):
            return {i: int(v * scale) for i, v in r.items()}

        xyz.append([integer(r) for r in m])
        scaled.append({k: integer(r) for k, r in form.items()})
    factors = determinants(xyz)
    assert factors[15] and factors[23], "identically singular transverse gauge"
    result = defaultdict(dict)
    for i, form in enumerate(scaled):
        for (u, v), w in factors[31 ^ (1 << i)].items():
            for (a, b), r in form.items():
                add(result[u + a, v + b], r, (-1) ** i * w)
    return [primitive(r) for r in result.values() if r]


def interface(cells, points, edge, right):
    i, j, d = edge
    a, left, n = trace(cells[i], d, True, i in right)
    b, other, m = trace(cells[j], d, False, j in right)
    assert a == b
    t = surface(a, 3)
    return minors(
        [t, derivative(t, 0), derivative(t, 1), surface(left, n), surface(other, m)],
        points,
    )
