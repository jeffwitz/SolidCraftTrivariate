"""Independent exact volume by parameter-space moments and a FreeCAD STEP check."""

import sys
import FreeCAD
import Part
from fractions import Fraction
from itertools import product
from math import comb, factorial, prod

limits = (Fraction(1, 5), Fraction(1, 6), Fraction(1, 4))


def simplex(powers):
    return Fraction(
        prod(factorial(i) for i in powers), factorial(sum(powers) + len(powers))
    )


def retained(powers):
    # The box minus three disjoint wedges with one high coordinate and
    # the low brick. Add back the corner tetrahedron using x_i=1-y_i.
    low = [limits[i] ** (p + 1) for i, p in enumerate(powers)]
    full = prod(Fraction(1, n + 1) for n in powers)
    result = full * (1 - prod(low))
    for k in range(3):
        others = [i for i in range(3) if i != k]
        factor = (1 - low[k]) / (powers[k] + 1)
        result -= (
            factor * prod(low[i] for i in others) * simplex([powers[i] for i in others])
        )
    for term in product(*(range(n + 1) for n in powers)):
        factor = (-1) ** sum(term) * prod(comb(n, k) for n, k in zip(powers, term))
        result += prod(low) * factor * simplex(term)
    return result


# Independent determinant of F = (42u+5vw,36v+4wu,30w+6uv).
volume = (
    42 * 36 * 30 * retained([0, 0, 0])
    - 42 * 4 * 6 * retained([2, 0, 0])
    - 36 * 5 * 6 * retained([0, 2, 0])
    - 30 * 5 * 4 * retained([0, 0, 2])
    + 2 * 5 * 4 * 6 * retained([1, 1, 1])
)
body = Part.read(sys.argv[1])
assert len(body.Solids) == 1 and body.isValid()
print("Retained volume (mm^3)", volume, float(volume), "OCCT", body.Volume)
assert abs(body.Volume - float(volume)) < float(volume) * 1e-8

if len(sys.argv) > 2:
    # At w=1, F_u cross F_v = (24u-216v,30v-252u,1492).
    # Subtract the cut triangle from the unit square. Pressure is inward.
    import ast
    import re
    from pathlib import Path

    a, b, _ = limits
    area = 1 - a * b / 2
    mu = Fraction(1, 2) - a * a * b / 6
    mv = Fraction(1, 2) - a * b * b / 6
    force = (216 * mv - 24 * mu, 252 * mu - 30 * mv, -1492 * area)
    record = Path(sys.argv[2]).read_text().splitlines()[0]
    for label, sign in (("force_N", 1), ("reaction_N", -1)):
        vector = ast.literal_eval(re.search(label + r" (\[[^]]+\])", record)[1])
        assert len(vector) == 3
        assert all(abs(n - sign * float(f)) < 1e-7 for n, f in zip(vector, force))
    v = float(record.split("volume_mm3 ")[1].split()[0])
    assert abs(v - float(volume)) < float(volume) * 1e-8
    print("Independent pressure resultant (N)", tuple(map(float, force)))
