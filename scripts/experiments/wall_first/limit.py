"""Constrain Cramer's gradient numerators on edges identified by the geometry oracle."""

from collections import defaultdict
from itertools import product, permutations
from math import lcm
from kernel import add, power, primitive


def chart(rows, state, limits, points):
    # Taylor expansion in inward coordinates; variable rail direction stays
    # in its original orientation. One extra order suffices before d/dxi.
    forms = defaultdict(dict)
    for key in product(range(4), repeat=3):
        indices = [3 - i if sign > 0 else i for i, sign in zip(key, state)]
        a, b, c = indices
        row = rows[16 * a + 4 * b + c]
        for (i, u), (j, v), (k, w) in product(*(power(3, x) for x in key)):
            if all(x <= n + 1 for x, n in zip((i, j, k), limits)):
                add(forms[i, j, k], row, u * v * w)
    g = {
        k: tuple(sum(x * points[i][d] for i, x in r.items()) for d in range(4))
        for k, r in forms.items()
    }
    scale = lcm(
        *(q.denominator for v in g.values() for q in v),
        *(q.denominator for r in forms.values() for q in r.values()),
    )
    matrix = [[{} for _ in range(5)] for _ in range(4)]
    for k, row in forms.items():
        for m in range(4):
            v = 1 if m == 0 else k[m - 1]
            index = tuple(a - (m == i + 1) for i, a in enumerate(k))
            if not v or any(x > n for x, n in zip(index, limits)):
                continue
            for i, a in enumerate(g[k]):
                if a:
                    matrix[m][i][index] = int(scale * a * v)
            if row:
                matrix[m][4][index] = {i: int(scale * a * v) for i, a in row.items()}
    return matrix


def convolve(a, b, limits, linear=False):
    out = defaultdict(dict if linear else int)
    for (x, y, z), u in a.items():
        for (i, j, k), v in b.items():
            if x + i > limits[0] or y + j > limits[1] or z + k > limits[2]:
                continue
            key = x + i, y + j, z + k
            if linear:
                add(out[key], v, u)
            else:
                out[key] += v * u
    return {k: v for k, v in out.items() if v}


def cramer(mat, limits):
    # Signed minors of the three complementary columns; use each once
    # with the geometric column, once with the unknown scalar field.
    den = {}
    nums = []
    for col in range(3):
        num = defaultdict(dict)
        cols = [i for i in range(4) if i != col]
        for row in range(4):
            minor = {}
            for perm in permutations(j for j in range(4) if j != row):
                sign = (-1) ** (
                    row
                    + col
                    + sum(a > b for i, a in enumerate(perm) for b in perm[i + 1 :])
                )
                a, b, c = [mat[j][i] for j, i in zip(perm, cols)]
                add(minor, convolve(convolve(a, b, limits), c, limits), sign)
            if not col:
                add(den, convolve(minor, mat[row][col], limits))
            for k, form in convolve(minor, mat[row][4], limits, True).items():
                add(num[k], form)
        nums.append(num)
    return den, nums


def coefficients(poly, state, exponent):
    return {
        sum(x for x, s in zip(k, state) if not s): v
        for k, v in poly.items()
        if v and all(not s or x == n for x, s, n in zip(k, state, exponent))
    }


def compatible(rows, points, state, orders):
    # Interiors of the singular rails, or a corner at their intersection.
    assert len(orders) == 2 and state.count(0) <= 1
    a, b = orders
    limits = tuple(max(x, y) if s else 12 for x, y, s in zip(a, b, state))
    den, nums = cramer(chart(rows, state, limits, points), limits)
    da, db = [coefficients(den, state, k) for k in orders]
    assert da and db
    if 0 in state:
        # Pure powers in the two transverse directions. Require membership
        # in their monomial ideal before comparing the two leading ratios.
        assert sum(x > 0 for x in a) == sum(x > 0 for x in b) == 1
        for num in nums:
            for k, row in num.items():
                if all(any(v < n for v, n in zip(k, q)) for q in orders) and row:
                    yield primitive(row)
    else:
        # At a double corner (r + st) divisibility follows from both edges.
        assert sorted(map(sum, orders)) == [1, 2]
    for num in nums:
        eq = defaultdict(dict)
        for p, q, sign in [(a, db, 1), (b, da, -1)]:
            for k, row in coefficients(num, state, p).items():
                for j, v in q.items():
                    add(eq[k + j], row, sign * v)
        for row in eq.values():
            if row:
                yield primitive(row)


def equations(cells, pts, singular):
    for i, states in singular.items():
        for state, orders in states.items():
            if 0 not in state and max(map(sum, orders)) < 2:
                continue
            if 0 not in state:
                if sorted(map(sum, orders)) == [1, 2] and max(map(max, orders)) == 1:
                    assert (
                        sum(
                            other.count(0) == 1
                            and all(not x or x == y for x, y in zip(other, state))
                            for other in states
                        )
                        == 2
                    )
                else:
                    assert any(
                        0 in other
                        and vals == orders
                        and all(not x or x == y for x, y in zip(other, state))
                        for other, vals in states.items()
                    )
                    continue
            yield (i, *state), list(compatible(cells[i], pts, state, orders))
