"""Independent integer polynomial oracle for the finite transition, not samples.

Controls in (sweep, height, depth) order, homogeneous weight depends only
on height. Use finite differences in power form then a tensor Bernstein
conversion on the reduced degree of the determinant numerator.
"""

from itertools import product
from math import comb, lcm
from collections import defaultdict

from fan import require


def transform(data, d, degree, coeff):
    out = defaultdict(int)
    for key, v in data.items():
        for i in range(key[d], degree + 1):
            target = key[:d] + (i,) + key[d + 1 :]
            out[target] += v * coeff(i, key[d])
    return {k: v for k, v in out.items() if v}


def power(values):
    poly = dict(zip(product(range(4), repeat=3), values, strict=True))
    for d in range(3):
        poly = transform(
            poly, d, 3, lambda i, j: (-1) ** (i - j) * comb(3, i) * comb(i, j)
        )
    return poly


def derivative(p, d):
    return {k[:d] + (k[d] - 1,) + k[d + 1 :]: v * k[d] for k, v in p.items() if k[d]}


def mul(p, q):
    out = defaultdict(int)
    for (a, b, c), v in p.items():
        for (x, y, z), w in q.items():
            out[a + x, b + y, c + z] += v * w
    return {k: v for k, v in out.items() if v}


def diff(p, q):
    return {
        k: p.get(k, 0) - q.get(k, 0)
        for k in p.keys() | q.keys()
        if p.get(k, 0) != q.get(k, 0)
    }


def jacobian(net):
    scale = lcm(*(x.denominator for p in net for x in p))
    x, y, z, w = (power(int(v * scale) for v in column) for column in zip(*net))
    require(w and all(i == k == 0 for i, j, k in w), "unexpected weight gauge")
    du, dv = [tuple(derivative(a, d) for a in (x, y, z)) for d in (0, 2)]
    out = {}
    for i, coord in enumerate([x, y, z]):
        # depth x sweep dotted with height, positive (x,z,-y).
        cross = diff(mul(dv[i - 2], du[i - 1]), mul(dv[i - 1], du[i - 2]))
        dz = diff(mul(derivative(coord, 1), w), mul(coord, derivative(w, 1)))
        out = diff(out, mul(cross, dz))
    require(out, "collapsed volume")
    # negate accumulator to restore determinant sign
    result = {k: -v for k, v in out.items()}
    dims = tuple(map(max, zip(*result)))
    for d, n in enumerate(dims):
        mult = lcm(*(comb(n, j) for j in range(n + 1)))
        result = transform(result, d, n, lambda i, j: comb(i, j) * (mult // comb(n, j)))
    require(min(result.values()) > 0, "Bernstein orientation inconclusive")
    return dims, set(result)


def zeros(net):
    dims, positive = jacobian(net)
    # Test all open strata. A Bernstein polynomial with nonnegative
    # coefficients vanishes iff every active coefficient vanishes.
    absent = {}
    for state in product((-1, 0, 1), repeat=3):
        distance = [
            tuple(
                0 if s == 0 else i if s < 0 else n - i
                for s, n, i in zip(state, dims, k)
            )
            for k in positive
        ]
        if min(map(sum, distance)):
            minimal = set()
            for k in sorted(set(distance), key=sum):
                if all(any(a > b for a, b in zip(q, k)) for q in minimal):
                    minimal.add(k)
            absent[state] = tuple(sorted(minimal))
    return absent


def restriction(controls, h, right):
    # Blossom evaluation at (0,h) or (h,1), independent of the builder.
    def ctrl(row, i):
        n = 3 - i if right else i
        start = i if right else 0
        return sum(
            row[start + k] * comb(n, k) * h**k * (1 - h) ** (n - k)
            for k in range(n + 1)
        )

    return [tuple(ctrl(row, i) for row in zip(*controls)) for i in range(4)]


def profile_error(old, new, h):
    # P(h*(2t²-t³)) versus the new cubic with stationary initial handle.
    # For g=t-t(1-t)^2 the linear part cancels. For m=2,3:
    # 0 <= t^m-g^m <= m*t^m*(1-t)^2 <= m*t²*(1-t)² <= m/16.
    a, b, c, d = old
    require(
        list(map(tuple, new)) == [tuple(a), tuple(a), *restriction(old, h, False)[2:]],
        "not a stationary wall",
    )

    def bound(i):
        u = 3 * (a[i] - 2 * b[i] + c[i])
        v = -a[i] + 3 * b[i] - 3 * c[i] + d[i]
        return (2 * h**2 * abs(u) + 3 * h**3 * abs(v)) / 16

    return sum(bound(i) for i in (0, 1))
