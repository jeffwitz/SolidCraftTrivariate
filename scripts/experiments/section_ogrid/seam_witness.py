"""Post-hoc exact non-removability checks at the reported ring extrema only."""

from fractions import Fraction as Q
import json
from pathlib import Path
import sympy as sp
from section import edges, plane


def audit(name):
    report = Path(__file__).resolve().parents[3] / "docs/results/section-ogrid"
    records = json.loads((report / (name + "-section.json")).read_text())[
        "ring_records"
    ]
    i = max(range(len(records)), key=lambda j: records[j]["max_sample"])
    if i % 2:
        raise ValueError("not an inner element")
    arcs = edges(plane(name))[0]
    # draw.py reports the inner edge at u=0 (front) or u=1 (Z caps).
    right = (i // 2 + int(name != "front")) % len(arcs)
    a, b = arcs[right - 1], arcs[right]
    if len(a) != 4 or len(b) != 4 or list(a[-1]) != list(b[0]):
        raise ValueError("not joined cubics")
    u = sp.Matrix(list(a[-1] - a[-2]))
    v = sp.Matrix(list(b[1] - b[0]))
    cross = sp.Matrix.hstack(u, v).det()
    if name == "front":
        if cross != sp.Rational(-2521, 536870912000000):
            raise ValueError("changed witness")
        return "first differences not parallel", cross
    q = Q(14020040, 3)
    if v != q * u:
        raise ValueError("changed first differences")
    left = sp.Matrix(list(a[-1] - 2 * a[-2] + a[-3]))
    right = sp.Matrix(list(b[2] - 2 * b[1] + b[0]))
    if not sp.Matrix.hstack(v, right - q * q * left).det():
        raise ValueError("changed curvature witness")
    return "parallel first differences, unequal signed curvatures", q


if __name__ == "__main__":
    for name in ["bottom", "top", "front"]:
        print(name, *audit(name))
