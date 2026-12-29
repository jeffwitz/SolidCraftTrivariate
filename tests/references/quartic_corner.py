"""Check the reference station maps symbolically with Python 3 and SymPy.

Power monomials go directly to simplex Bernstein form. The production
constructor instead evaluates the lift at rational parameters, extracts
tensor controls and certifies each of the actual hexahedral restrictions.
"""

from itertools import product
from math import comb

from sympy import Matrix, Poly, Rational, expand, prod, symbols

x, y, z = symbols("x y z")


def disk(u, v):
    return u * (1 + v), v * (1 + u + v), 1 + v - u * v


def octant():
    # Evaluate the quartic extension independently on the four faces.
    # This is its polynomial form without any radial division.
    h, k, g = (1 + z) ** 2, (1 + y + z) ** 2, 1 + y - x * y
    base = (
        x * (1 + y) * g + x * (1 + z) * h - x,
        y * (1 + x + y) * g + y * (1 + z) * k - y * (1 + y) ** 2,
        z * (1 + x + z) * h + z * (1 + y + z) * k - z * (1 + z) ** 3,
        g**2 + (1 + z - x * z) * h + (1 + z - y * z) * k - (1 + y) ** 2 - (1 + z) ** 3,
    )
    correction = (
        3 * x + 5 * y + 6 * z,
        2 * x + 2 * y + 3 * z,
        2 * x + 3 * y + 4 * z,
        -6 * x - 9 * y - 10 * z,
    )
    return tuple(expand(a + x * y * z * b) for a, b in zip(base, correction))


def positive(polynomial, variables, expected):
    p = Poly(polynomial, *variables)
    n = p.total_degree()
    # The unlisted barycentric coordinate is 1 - sum(variables).
    terms = []
    for b, value in p.terms():
        multinomial = prod(comb(n - sum(b[:k]), i) for k, i in enumerate(b))
        terms.append((b, value * Rational(1, multinomial)))
    coefficients = []
    for a in product(range(n + 1), repeat=len(variables)):
        if sum(a) <= n:
            coefficients.append(
                sum(c * prod(comb(i, j) for i, j in zip(a, b)) for b, c in terms)
            )
    assert len(coefficients) == comb(n + len(variables), n)
    result = len(coefficients), min(coefficients), max(coefficients)
    assert result == expected and result[1] > 0, result
    return result


def orientation(mapping, variables, weights, determinant):
    matrix = Matrix([[v.diff(u) for v in mapping] for u in variables] + [list(mapping)])
    det = matrix.det(method="berkowitz").expand()
    print("weight", positive(mapping[-1], variables, weights))
    print("determinant", positive(det, variables, determinant))


def main():
    quarter = disk(x, y)
    assert tuple(expand(v.subs(x, 1 - y)) for v in quarter) == (1 - y**2, 2 * y, 1 + y**2)
    assert expand((quarter[0] - x * quarter[-1]).subs(y, 0)) == 0
    assert expand((quarter[1] - y * quarter[-1]).subs(x, 0)) == 0
    orientation(quarter, (x, y), (6, 1, 2), (10, 1, 8))
    volume = octant()
    assert all(Poly(v, x, y, z).total_degree() <= 4 for v in volume)
    for i, u in enumerate((x, y, z)):
        assert volume[i].subs(u, 0) == 0
        face = [v.subs(u, 0) for j, v in enumerate(volume) if j != i]
        rim = disk(*(v for v in (x, y, z) if v != u))
        gauge = [(1 + y + z) ** 2, (1 + z) ** 2, 1 + y - x * y][i]
        assert all(expand(a - gauge * b) == 0 for a, b in zip(face, rim))
    a, b, c = x * (2 - x), 2 * y, 1 + 2 * z + (y + z) ** 2
    s = a**2 + b**2
    cap = (a * c, b * c, (c**2 - s) / 2, (c**2 + s) / 2)
    assert all(expand((v - w).subs(x, 1 - y - z)) == 0 for v, w in zip(volume, cap))
    assert expand(sum(v**2 for v in cap[:-1]) - cap[-1] ** 2) == 0
    orientation(volume, (x, y, z), (35, 1, 8), (455, 1, 4096))


if __name__ == "__main__":
    main()
