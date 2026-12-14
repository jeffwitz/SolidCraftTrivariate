"""Independent volume oracle for the two original polynomial sketches (mm)."""

import numpy as np
import json
from scipy.integrate import quad
from numpy.polynomial import Polynomial as P

a = json.load(open("tests/regressions/perforated_clearance.json"))


def loop(row):
    spans = []
    t = P([0, 1])
    for e in row["nurbs_entities"]:
        p = np.array(e["controls"])
        p = p[:, :2] / p[:, 2:]
        spans.append(
            [
                sum(
                    c * w
                    for c, w in zip(
                        col,
                        [(1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t**3],
                    )
                )
                for col in p.T
            ]
        )
    return spans


A, B = map(loop, [a["base"]["operations"][0], a["side"]])


def area(s):
    return abs(sum((y * x.deriv()).integ()(1) for x, y in s))


def width(s, u):
    v = [
        y(r.real)
        for x, y in s
        for r in (x - u).roots()
        if abs(r.imag) < 1e-10 and 0 <= r.real < 1
    ]
    return max(v) - min(v) if v else 0


events = sorted(
    set(x(t.real) for x, y in A + B for t in [0, *x.deriv().roots()] if 0 <= t.real < 1)
)
common = sum(
    quad(lambda u: width(A, u) * width(B, u), i, j)[0]
    for i, j in zip(events, events[1:])
)
print(area(A), area(B), common, 80.5 * 48 * 50 - area(A) * 50 - area(B) * 40 + common)
