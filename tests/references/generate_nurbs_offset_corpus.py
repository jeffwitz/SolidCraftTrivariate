#!/usr/bin/env python3
"""Generate genuine nonuniform rational B-spline offset inputs."""
import json
from fractions import Fraction as F
from math import lcm
from pathlib import Path


OUT = Path(__file__).with_name("nurbs_offset_corpus.json")
SEED = 314159


def s(value):
    value = F(value)
    return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"


def elevate(controls, target_degree):
    rows = [[F(x) for x in row] for row in controls]
    while len(rows) - 1 < target_degree:
        degree = len(rows) - 1
        out = [rows[0]]
        for i in range(1, degree + 1):
            out.append([F(i, degree + 1) * rows[i - 1][j] +
                        F(degree + 1 - i, degree + 1) * rows[i][j]
                        for j in range(3)])
        out.append(rows[-1])
        rows = out
    return rows


def find_span(degree, knots, control_count, value):
    n = control_count - 1
    if value == knots[n + 1]:
        return n
    return next(i for i in range(degree, n + 1) if knots[i] <= value < knots[i + 1])


def insert_knot(degree, knots, controls, value):
    n = len(controls) - 1
    k = find_span(degree, knots, len(controls), value)
    multiplicity = sum(u == value for u in knots)
    new_controls = [None] * (len(controls) + 1)
    for i in range(0, k - degree + 1):
        new_controls[i] = controls[i]
    for i in range(k - multiplicity, n + 1):
        new_controls[i + 1] = controls[i]
    for i in range(k - degree + 1, k - multiplicity + 1):
        denominator = knots[i + degree] - knots[i]
        alpha = F(0) if denominator == 0 else (value - knots[i]) / denominator
        new_controls[i] = [alpha * controls[i][j] + (1 - alpha) * controls[i - 1][j]
                           for j in range(3)]
    new_knots = knots[:k + 1] + [value] + knots[k + 1:]
    return new_knots, new_controls


def unit_rotation(cosine, sine, vector):
    x, y = vector
    return cosine * x - sine * y, sine * x + cosine * y


def conic_controls(case, radius):
    cx, cy = map(F, case["center"])
    half_cos, half_sin = map(F, case["half_angle"])
    start_cos, start_sin = map(F, case["start_direction"])
    start = (start_cos, start_sin)
    middle = unit_rotation(half_cos, half_sin, start)
    end_cos = half_cos * half_cos - half_sin * half_sin
    end_sin = 2 * half_cos * half_sin
    end = unit_rotation(end_cos, end_sin, start)
    return [[cx + radius * start[0], cy + radius * start[1], F(1)],
            [half_cos * cx + radius * middle[0],
             half_cos * cy + radius * middle[1], half_cos],
            [cx + radius * end[0], cy + radius * end[1], F(1)]]


def common_integer_gauge(controls):
    denominator = lcm(*(v.denominator for row in controls for v in row))
    encoded = [[int(v * denominator) for v in row] for row in controls]
    if any(abs(v) >= 2**62 for row in encoded for v in row):
        raise OverflowError("generated homogeneous NURBS coefficients exceed i64 headroom")
    return encoded


def make_case(degree, target_continuity, variant, half_angle, start_direction, center, radius, distance, *, generic=False):
    case_id = f"nurbs-p{degree}-C{target_continuity}-v{variant}"
    case = {
        "source_id": case_id,
        "degree": degree,
        "domain": [0, 30],
        "center": [s(center[0]), s(center[1])],
        "radius": s(radius),
        "half_angle": [s(half_angle[0]), s(half_angle[1])],
        "start_direction": [s(start_direction[0]), s(start_direction[1])],
        "offset_mm": s(distance),
        "side": "left",
        "max_deviation_mm": "1/1000",
        "max_depth": 12,
    }
    if degree == 3:
        mult = 3 - target_continuity
    else:
        mult = 5 - target_continuity
    internal = [(3, 1), (13, mult), (25, 1)]
    knots = [F(0)] * (degree + 1) + [F(30)] * (degree + 1)
    source_controls = elevate(conic_controls(case, F(radius)), degree)
    if generic:
        # Seeded rational perturbation of one interior homogeneous ordinate.
        # This preserves positive weights while removing the circle identity.
        source_controls[1][0] += F(1, 97)
        case["curve_class"] = "generic-rational"
    else:
        case["curve_class"] = "rational-circle"
    for value, count in internal:
        for _ in range(count):
            knots, source_controls = insert_knot(degree, knots, source_controls, F(value))
    case["knots"] = [int(k) for k in knots]
    case["controls"] = common_integer_gauge(source_controls)
    case["continuity_at_knots"] = [
        {"value": value, "multiplicity": count, "nominal_continuity": degree - count}
        for value, count in internal
    ]
    return case


def closed_circle_case(degree, reverse=False):
    """Four exact rational quarter-arcs; source is geometrically closed."""
    controls = []
    arc = [[F(1), F(0), F(1)], [F(1), F(1), F(1)], [F(0), F(2), F(2)]]
    previous_end = None
    for quarter in range(4):
        full_arc = []
        for xw, yw, w in arc:
            for _ in range(quarter):
                xw, yw = -yw, xw
            full_arc.append([xw, yw, w])
        if previous_end is not None:
            scale = previous_end[2] / full_arc[0][2]
            full_arc = [[scale * x for x in row] for row in full_arc]
        raised = elevate(full_arc, degree)
        if previous_end is None:
            controls.extend(raised)
        else:
            if raised[0] != previous_end:
                raise AssertionError("degree-elevated closed-circle join mismatch")
            controls.extend(raised[1:])
        previous_end = raised[-1]
    knots = [F(0)] * (degree + 1) + [F(2)] * degree + [F(5)] * degree + [F(8)] * degree + [F(10)] * (degree + 1)
    if reverse:
        knots = [F(10) - value for value in reversed(knots)]
        controls = list(reversed(controls))
    return {
        "source_id": f"closed-circle-p{degree}-{('reverse' if reverse else 'forward')}",
        "degree": degree, "domain": [0, 10], "center": ["0", "0"],
        "radius": "1", "offset_mm": "1/5",
        "side": "right" if reverse else "left", "max_deviation_mm": "1/1000",
        "max_depth": 12, "knots": [int(k) for k in knots],
        "controls": common_integer_gauge(controls),
        "continuity_at_knots": [
            {"value": value, "multiplicity": degree, "nominal_continuity": 0}
            for value in (2, 5, 8)
        ],
        "closed_source": True, "orientation": "reversed" if reverse else "forward",
        "curve_class": "closed-rational-circle",
    }


def malformed_multiplicity_case():
    degree = 3
    return {
        "source_id": "invalid-internal-multiplicity-p3",
        "degree": degree,
        "domain": [0, 2],
        "offset_mm": "1/5", "side": "left",
        "max_deviation_mm": "1/1000", "max_depth": 12,
        "knots": [0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2, 2, 2],
        "controls": [[i, 0, 1] for i in range(9)],
        "expected_refusal_contains": "ExcessiveMultiplicity",
    }


def main():
    specifications = [
        (3, 2, (F(4, 5), F(3, 5)), (F(5, 13), F(12, 13)), (F(2, 7), F(-1, 3)), F(3), F(1, 5)),
        (3, 1, (F(5, 13), F(12, 13)), (F(3, 5), F(4, 5)), (F(-4, 9), F(2, 5)), F(7, 2), F(1, 7)),
        (3, 0, (F(8, 17), F(15, 17)), (F(12, 13), F(5, 13)), (F(3, 8), F(5, 6)), F(5, 2), F(1, 9)),
        (5, 2, (F(4, 5), F(3, 5)), (F(8, 17), F(15, 17)), (F(1, 6), F(-2, 5)), F(11, 3), F(1, 6)),
        (5, 1, (F(5, 13), F(12, 13)), (F(5, 13), F(12, 13)), (F(-3, 7), F(4, 11)), F(9, 4), F(1, 8)),
        (5, 0, (F(8, 17), F(15, 17)), (F(3, 5), F(4, 5)), (F(2, 9), F(3, 10)), F(13, 5), F(1, 10)),
    ]
    cases = [make_case(p, continuity, i, half, direction, center, radius, distance)
             for i, (p, continuity, half, direction, center, radius, distance)
             in enumerate(specifications)]
    cases.extend([
        make_case(3, 2, 6, (F(4, 5), F(3, 5)), (F(5, 13), F(12, 13)),
                  (F(2, 7), F(-1, 3)), F(3), F(1, 5), generic=True),
        make_case(5, 1, 7, (F(5, 13), F(12, 13)), (F(3, 5), F(4, 5)),
                  (F(-4, 9), F(2, 5)), F(7, 2), F(1, 7), generic=True),
    ])
    cases.extend([closed_circle_case(3), closed_circle_case(5),
                  closed_circle_case(3, True), closed_circle_case(5, True)])
    payload = {"schema": "planar-nurbs-offset-corpus-v1", "seed": SEED,
               "construction": "exact rational degree elevation and knot insertion of rational circular conics",
               "cases": cases, "invalid_cases": [malformed_multiplicity_case()]}
    OUT.write_text(json.dumps(payload, indent=2) + "\n")


if __name__ == "__main__":
    main()
