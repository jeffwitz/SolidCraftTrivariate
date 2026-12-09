#!/usr/bin/env python3
"""Generate a two-parent G+Smo XML order witness and exact rational oracle."""

from fractions import Fraction
import json
from pathlib import Path


ROOT = Path(__file__).parent
DEGREES = [1, 2, 3]
SHAPE = [3, 4, 5]
KNOTS = [
    [Fraction(0), Fraction(0), Fraction(1, 3), Fraction(1), Fraction(1)],
    [
        Fraction(-1, 2), Fraction(-1, 2), Fraction(-1, 2), Fraction(0),
        Fraction(1, 2), Fraction(1, 2), Fraction(1, 2),
    ],
    [
        Fraction(2), Fraction(2), Fraction(2), Fraction(2), Fraction(12, 5),
        Fraction(3), Fraction(3), Fraction(3), Fraction(3),
    ],
]
DOMAINS = [[Fraction(0), Fraction(1)], [Fraction(-1, 2), Fraction(1, 2)], [Fraction(2), Fraction(3)]]


def pair(value):
    return [value.numerator, value.denominator]


def region(parent, axis, upper):
    tangent_axes = [[1, 2], [0, 2], [0, 1]][axis]
    return {
        "parent": parent,
        "axis": axis,
        "upper": upper,
        "domain": [[pair(x) for x in DOMAINS[tangent_axis]] for tangent_axis in tangent_axes],
    }


def build_parent(parent_id, global_w_offset):
    controls = []
    for u in range(SHAPE[0]):
        for v in range(SHAPE[1]):
            for w in range(SHAPE[2]):
                global_w = global_w_offset + w
                weight = 1 + 7 * u + 3 * v + 2 * global_w
                x = 2 + 19 * u + 5 * v + global_w
                y = 3 + u + 13 * v + 4 * global_w
                z = 7 + 2 * u + 3 * v + 17 * global_w
                controls.append([x * weight, y * weight, z * weight, weight])
    return {
        "id": parent_id,
        "degrees": DEGREES,
        "knots": [[pair(value) for value in axis] for axis in KNOTS],
        "shape": SHAPE,
        "controls": controls,
    }


def bspline(i, degree, parameter, knots):
    if degree == 0:
        return Fraction(int(knots[i] <= parameter < knots[i + 1]))
    left_denominator = knots[i + degree] - knots[i]
    right_denominator = knots[i + degree + 1] - knots[i + 1]
    left = Fraction(0) if not left_denominator else (parameter - knots[i]) / left_denominator * bspline(i, degree - 1, parameter, knots)
    right = Fraction(0) if not right_denominator else (knots[i + degree + 1] - parameter) / right_denominator * bspline(i + 1, degree - 1, parameter, knots)
    return left + right


def bspline_derivative(i, degree, parameter, knots):
    if degree == 0:
        return Fraction(0)
    left_denominator = knots[i + degree] - knots[i]
    right_denominator = knots[i + degree + 1] - knots[i + 1]
    left = Fraction(0) if not left_denominator else degree / left_denominator * bspline(i, degree - 1, parameter, knots)
    right = Fraction(0) if not right_denominator else degree / right_denominator * bspline(i + 1, degree - 1, parameter, knots)
    return left - right


def evaluate(parent, point):
    basis = []
    derivatives = []
    for axis in range(3):
        knots = KNOTS[axis]
        degree = DEGREES[axis]
        parameter = point[axis]
        basis.append([bspline(i, degree, parameter, knots) for i in range(SHAPE[axis])])
        derivatives.append([bspline_derivative(i, degree, parameter, knots) for i in range(SHAPE[axis])])

    homogeneous = [Fraction(0) for _ in range(4)]
    homogeneous_derivatives = [[Fraction(0) for _ in range(4)] for _ in range(3)]
    for u in range(SHAPE[0]):
        for v in range(SHAPE[1]):
            for w in range(SHAPE[2]):
                index = (u * SHAPE[1] + v) * SHAPE[2] + w
                control = parent["controls"][index]
                scalar = basis[0][u] * basis[1][v] * basis[2][w]
                scalar_derivatives = [
                    derivatives[0][u] * basis[1][v] * basis[2][w],
                    basis[0][u] * derivatives[1][v] * basis[2][w],
                    basis[0][u] * basis[1][v] * derivatives[2][w],
                ]
                for component in range(4):
                    homogeneous[component] += scalar * control[component]
                    for axis in range(3):
                        homogeneous_derivatives[axis][component] += scalar_derivatives[axis] * control[component]

    weight = homogeneous[3]
    position = [homogeneous[axis] / weight for axis in range(3)]
    jacobian = []
    for axis in range(3):
        derivative_weight = homogeneous_derivatives[axis][3]
        jacobian.append([
            (homogeneous_derivatives[axis][coordinate] * weight - homogeneous[coordinate] * derivative_weight)
            / (weight * weight)
            for coordinate in range(3)
        ])
    return {"position": [pair(value) for value in position], "derivatives": [[pair(value) for value in row] for row in jacobian]}


def expected_parent(parent, point):
    values = evaluate(parent, point)
    return {
        "native_parent_id": parent["id"],
        "position": values["position"],
        "dX_dparam": [
            [values["derivatives"][axis][coordinate] for axis in range(3)]
            for coordinate in range(3)
        ],
    }


def main():
    zeta = build_parent("zeta-parent", 0)
    alpha = build_parent("alpha-parent", 4)
    interface = {
        "first": region("zeta-parent", 2, True),
        "second": region("alpha-parent", 2, False),
        "orientation": {"swap": False, "flip_first": False, "flip_second": False},
    }
    boundary_regions = []
    omitted = {("zeta-parent", 2, True), ("alpha-parent", 2, False)}
    for parent in [zeta, alpha]:
        for axis in range(3):
            for upper in [False, True]:
                if (parent["id"], axis, upper) in omitted:
                    continue
                boundary_regions.append({
                    "region": region(parent["id"], axis, upper),
                    "feature": f"outer-{parent['id']}-{axis}-{upper}",
                    "lineage": None,
                    "metadata": {},
                })

    body = {
        "schema": "native_nurbs_body_v1",
        "parents": [zeta, alpha],
        "interfaces": [interface],
        "boundary_regions": boundary_regions,
        "embedded_edges": [],
    }
    (ROOT / "asymmetric_native_body.json").write_text(json.dumps(body, indent=2) + "\n")

    domain_fractions = [
        [Fraction(271, 1000), Fraction(419, 1000), Fraction(683, 1000)],
        [Fraction(637, 1000), Fraction(223, 1000), Fraction(517, 1000)],
    ]
    points = [
        [domain[0] + fraction * (domain[1] - domain[0]) for domain, fraction in zip(DOMAINS, fractions)]
        for fractions in domain_fractions
    ]
    expected = {
        "schema": "independent_exact_nurbs_witness_v1",
        "oracle": "Python fractions Cox-de-Boor basis and quotient-rule derivatives",
        "axes": ["u", "v", "w"],
        "samples": [
            {
                "domain_fraction": [pair(value) for value in fractions],
                "parameter": [pair(value) for value in point],
                "parents": [expected_parent(parent, point) for parent in [alpha, zeta]],
            }
            for fractions, point in zip(domain_fractions, points)
        ],
    }
    (ROOT / "asymmetric_exact_values.json").write_text(json.dumps(expected, indent=2) + "\n")


if __name__ == "__main__":
    main()
