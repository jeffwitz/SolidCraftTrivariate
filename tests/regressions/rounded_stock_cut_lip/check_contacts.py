"""Check a polynomial contact on each cubic span of the through-cut reproducer."""

import json
import sys
from fractions import Fraction as F
from math import comb, hypot
import numpy as np


def add(a, b):
    return [
        (a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
        for i in range(max(len(a), len(b)))
    ]


def mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def scale(a, s):
    return [v * s for v in a]


def diff(a):
    return [i * x for i, x in enumerate(a) if i]


def sub(a, b):
    return add(a, scale(b, -1))


def evalp(a, t):
    return sum(x * t**i for i, x in enumerate(a))


def power(c):
    n = len(c) - 1
    return [
        sum(
            c[j] * comb(n, j) * comb(n - j, i - j) * (-1) ** (i - j)
            for j in range(i + 1)
        )
        for i in range(n + 1)
    ]


def bern(c):
    n = len(c) - 1
    return [
        sum(c[j] * F(comb(i, j), comb(n, j)) for j in range(i + 1))
        for i in range(n + 1)
    ]


def half(c):
    first = []
    last = []
    while c:
        first.append(c[0])
        last.append(c[-1])
        c = [(a + b) / 2 for a, b in zip(c, c[1:])]
    return first, list(reversed(last))


def positive(c, remaining=12):
    if min(c) > 0:
        return True
    if remaining == 0 or c[0] <= 0 or c[-1] <= 0:
        return False
    left, right = half(c)
    return positive(left, remaining - 1) and positive(right, remaining - 1)


def try_curve(b, d):
    c = []
    p = b["degrees"][0]
    net = b["controls"]
    n = b["degrees"][2] + 1
    assert b["degrees"][:2] == [3, 1]
    assert len({net[(2 * j + 1) * n + n - 1][3] for j in range(p + 1)}) == 1
    for j in range(p + 1):
        h = net[(2 * j + 1) * n + n - 1]
        c.append([F(h[i], h[3]) for i in [0, 1]])
    P = [power([row[a] for row in c]) for a in range(2)]
    H = [diff(x) for x in P]
    s2 = add(mul(H[0], H[0]), mul(H[1], H[1]))
    back = net[n - 1]
    rad = [F(back[a], back[3]) - c[0][a] for a in range(2)]
    sign = 1 if H[0][0] * rad[1] - H[1][0] * rad[0] > 0 else -1
    r = F(1, 4)
    eps = F(1, 1000)
    grid = 10**6
    # Only candidate construction uses floats. Re-read the snapped controls as fractions.
    coll = np.array([i / d for i in range(d + 1)])
    matrix = [
        [comb(d, j) * t**j * (1 - t) ** (d - j) for j in range(d + 1)] for t in coll
    ]
    samples = []
    for t in coll:
        h = [float(evalp(h, t)) for h in H]
        s = hypot(*h)
        samples.append(
            [
                float(evalp(P[0], t)) - sign * float(r) * h[1] / s,
                float(evalp(P[1], t)) + sign * float(r) * h[0] / s,
            ]
        )
    o = [
        [F(round(float(v) * grid), grid) for v in row]
        for row in np.linalg.solve(matrix, samples)
    ]
    E = [sub(power([row[a] for row in o]), P[a]) for a in range(2)]
    tang = add(mul(H[0], E[0]), mul(H[1], E[1]))
    norm = scale(sub(mul(H[0], E[1]), mul(H[1], E[0])), sign)
    # Tangential and signed-normal errors are each less than half the tolerance.
    gates = [
        s2,
        norm,
        sub(mul(norm, norm), scale(s2, (r - eps / 2) ** 2)),
        sub(scale(s2, (r + eps / 2) ** 2), mul(norm, norm)),
        sub(scale(s2, (eps / 2) ** 2), mul(tang, tang)),
    ]
    return all(positive(bern(g)) for g in gates)


def main():
    with open(sys.argv[1]) as input_file:
        blocks = json.load(input_file)["blocks"]
    for b in blocks:
        for degree in range(3, 13):
            if try_curve(b, degree):
                print(b["id"], "contact degree", degree)
                break
        else:
            raise AssertionError(f"contact certificate failed for {b['id']}")
    assert len(blocks) == 6


if __name__ == "__main__":
    main()
