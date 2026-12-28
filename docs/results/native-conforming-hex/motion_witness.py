"""Recheck element 1477 of the moved flange by exact polynomial interpolation."""

from itertools import product
from pathlib import Path
import sys
import sympy as sp
from screen import order


def determinant(path, label):
    coords, elements = Path(path).read_text().split("*ELEMENT")
    points = {}
    for line in coords.splitlines()[1:]:
        key, *xyz = line.split(",")
        points[int(key)] = list(map(sp.Rational, xyz))
    line = next(
        r
        for r in elements.replace(",\n", ",").splitlines()[1:]
        if int(r.split(",")[0]) == label
    )
    number, *ids = map(int, line.split(","))
    assert number == label and len(ids) == 20
    # The serendipity space has at most one squared variable per monomial.
    u, v, w = sp.symbols("u v w")
    terms = [
        u**i * v**j * w**k
        for i, j, k in product(range(3), repeat=3)
        if (i, j, k).count(2) <= 1
    ]

    def row(p):
        return [t.subs(dict(zip((u, v, w), p))) for t in terms]

    matrix = sp.Matrix([row([sp.Rational(int(t), 2) for t in r]) for r in order])
    field = sp.Matrix([terms]) * matrix.inv() * sp.Matrix([points[i] for i in ids])
    return field.jacobian([u, v, w]).subs({u: 0, v: sp.Rational(11, 20), w: 0}).det()


if __name__ == "__main__":
    d = determinant(sys.argv[1], 1477)
    print(d, float(d))
