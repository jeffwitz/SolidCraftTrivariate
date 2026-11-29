#!/usr/bin/env python3
"""Independent rational NURBS offset oracle based on exact Cox-de Boor.

The input is a true nonuniform B-spline control net, not a polygonal sample.
All source evaluations, knot insertions, span extractions and offset points at
rational stations use Fraction arithmetic. Native-output diagnostics consume
a test-only JSON report and compare against the original NURBS curve.
"""
from __future__ import annotations

import argparse
import json
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path

import mpmath as mp


CORPUS = Path(__file__).with_name("nurbs_offset_corpus.json")
SAMPLES = (F(0), F(1, 8), F(1, 4), F(1, 2), F(3, 4), F(7, 8), F(1))


def q(value):
    return F(value)


def sqrt_fraction(value):
    if value < 0:
        return None
    a, b = isqrt(value.numerator), isqrt(value.denominator)
    return F(a, b) if a * a == value.numerator and b * b == value.denominator else None


def cox_basis(degree, knots, control_count, parameter):
    """Evaluate all N_i,p at an interior parameter by Cox-de Boor recursion."""
    u = q(parameter)
    basis = [F(1) if (knots[i] <= u < knots[i + 1]) or
             (u == knots[-1] and i == control_count - 1) else F(0)
             for i in range(len(knots) - 1)]
    for p in range(1, degree + 1):
        next_basis = []
        for i in range(len(basis) - 1):
            left_den = knots[i + p] - knots[i]
            right_den = knots[i + p + 1] - knots[i + 1]
            left = F(0) if left_den == 0 else (u - knots[i]) * basis[i] / left_den
            right = F(0) if right_den == 0 else (knots[i + p + 1] - u) * basis[i + 1] / right_den
            next_basis.append(left + right)
        basis = next_basis
    if len(basis) != control_count:
        raise ValueError("Cox-de Boor basis/control count mismatch")
    return basis


def derivative_net(degree, knots, controls):
    out = []
    for i in range(len(controls) - 1):
        den = knots[i + degree + 1] - knots[i + 1]
        if den == 0:
            out.append([F(0) for _ in controls[i]])
        else:
            out.append([degree * (controls[i + 1][j] - controls[i][j]) / den
                        for j in range(len(controls[i]))])
    return knots[1:-1], out


def cox_homogeneous(degree, knots, controls, parameter):
    basis = cox_basis(degree, knots, len(controls), parameter)
    return [sum(basis[i] * controls[i][j] for i in range(len(controls)))
            for j in range(len(controls[0]))]


def cox_homogeneous_and_derivative(degree, knots, controls, parameter):
    h = cox_homogeneous(degree, knots, controls, parameter)
    dknots, dcontrols = derivative_net(degree, knots, controls)
    dh = cox_homogeneous(degree - 1, dknots, dcontrols, parameter)
    return h, dh


def euclidean_point_tangent(h, dh):
    xw, yw, w = h
    dxw, dyw, dw = dh
    if w <= 0:
        raise ValueError("nonpositive rational denominator")
    point = (xw / w, yw / w)
    tangent = ((dxw * w - xw * dw) / (w * w),
               (dyw * w - yw * dw) / (w * w))
    return point, tangent


def evaluate_nurbs(case, parameter):
    knots = list(map(q, case["knots"]))
    controls = [[q(v) for v in row] for row in case["controls"]]
    h, dh = cox_homogeneous_and_derivative(case["degree"], knots, controls, q(parameter))
    return euclidean_point_tangent(h, dh)


def find_span(degree, knots, control_count, parameter):
    n = control_count - 1
    if parameter == knots[n + 1]:
        return n
    for i in range(degree, n + 1):
        if knots[i] <= parameter < knots[i + 1]:
            return i
    raise ValueError(f"parameter {parameter} outside clamped spline domain")


def insert_knot(degree, knots, controls, value):
    n = len(controls) - 1
    k = find_span(degree, knots, len(controls), value)
    s = sum(u == value for u in knots)
    output = [None] * (len(controls) + 1)
    for i in range(k - degree + 1):
        output[i] = controls[i]
    for i in range(k - s, n + 1):
        output[i + 1] = controls[i]
    for i in range(k - degree + 1, k - s + 1):
        den = knots[i + degree] - knots[i]
        alpha = F(0) if den == 0 else (value - knots[i]) / den
        output[i] = [alpha * controls[i][j] + (1 - alpha) * controls[i - 1][j]
                     for j in range(len(controls[i]))]
    return knots[:k + 1] + [value] + knots[k + 1:], output


def degree_elevate(controls, target_degree):
    rows = [[q(x) for x in row] for row in controls]
    while len(rows) - 1 < target_degree:
        p = len(rows) - 1
        out = [rows[0]]
        for i in range(1, p + 1):
            out.append([F(i, p + 1) * rows[i - 1][j] +
                        F(p + 1 - i, p + 1) * rows[i][j]
                        for j in range(3)])
        out.append(rows[-1])
        rows = out
    return rows


def extract_bezier_spans(case):
    degree = case["degree"]
    knots = list(map(q, case["knots"]))
    controls = [[q(v) for v in row] for row in case["controls"]]
    internal = sorted(set(knots[degree + 1:-degree - 1]))
    for knot in internal:
        while knots.count(knot) < degree:
            knots, controls = insert_knot(degree, knots, controls, knot)
    spans = []
    for index in range(degree, len(controls)):
        a, b = knots[index], knots[index + 1]
        if a < b:
            spans.append({"source_span_index": len(spans), "interval": [a, b],
                          "controls": controls[index - degree:index + 1]})
    return spans


def evaluate_bezier(controls, t):
    rows = [[q(v) for v in row] for row in controls]
    while len(rows) > 1:
        rows = [[(1 - t) * a + t * b for a, b in zip(rows[i], rows[i + 1])]
                for i in range(len(rows) - 1)]
    h = rows[0]
    return (h[0] / h[2], h[1] / h[2])


def bernstein_product(a, b):
    """Exact Bernstein coefficients for a product of two polynomials."""
    p, q = len(a) - 1, len(b) - 1
    return [sum((a[i] * b[k-i] * F(comb(p, i) * comb(q, k-i), comb(p+q, k))
                 for i in range(max(0, k-q), min(p, k)+1)), F(0))
            for k in range(p+q+1)]


def prove_circle_span(controls, center, radius):
    x = [row[0] - center[0] * row[2] for row in controls]
    y = [row[1] - center[1] * row[2] for row in controls]
    w = [row[2] for row in controls]
    xx, yy, ww = bernstein_product(x, x), bernstein_product(y, y), bernstein_product(w, w)
    return all(xx[i] + yy[i] == radius * radius * ww[i] for i in range(len(xx)))


def bezier_endpoint_jet(controls, interval, order, *, at_right):
    """Return one-sided Euclidean endpoint derivatives in the source parameter."""
    p = len(controls) - 1
    dt = interval[1] - interval[0]
    rows = [[q(v) for v in row] for row in controls]
    end = -1 if at_right else 0
    h = rows[end]
    if order == 0:
        return (h[0] / h[2], h[1] / h[2])
    dh = [p * (rows[-1][j] - rows[-2][j]) if at_right else
          p * (rows[1][j] - rows[0][j]) for j in range(3)]
    if order == 1:
        tangent = ((dh[0] * h[2] - h[0] * dh[2]) / h[2] ** 2,
                   (dh[1] * h[2] - h[1] * dh[2]) / h[2] ** 2)
        return tuple(v / dt for v in tangent)
    ddh = [(p * (p - 1) * (rows[-1][j] - 2 * rows[-2][j] + rows[-3][j])) if at_right else
           (p * (p - 1) * (rows[2][j] - 2 * rows[1][j] + rows[0][j]))
           for j in range(3)]
    xw, yw, w = h
    dxw, dyw, dw = dh
    ddxw, ddyw, ddw = ddh
    first = ((dxw * w - xw * dw) / w**2, (dyw * w - yw * dw) / w**2)
    second = (ddxw / w - xw * ddw / w**2 - 2 * first[0] * dw / w,
              ddyw / w - yw * ddw / w**2 - 2 * first[1] * dw / w)
    return tuple(v / (dt * dt) for v in second)


def exact_offset_point(case, parameter):
    point, tangent = evaluate_nurbs(case, parameter)
    speed = sqrt_fraction(tangent[0] ** 2 + tangent[1] ** 2)
    if speed is None or speed == 0:
        raise ValueError(f"{case['source_id']}: tangent normal is not rational/nonzero at {parameter}")
    distance = q(case["offset_mm"])
    sign = 1 if case["side"] == "left" else -1
    return (point[0] - sign * distance * tangent[1] / speed,
            point[1] + sign * distance * tangent[0] / speed)


def expected_offset_spans(case):
    """Independent analytic circle offset, then exact rational knot insertion."""
    degree = case["degree"]
    meta = {k: case[k] for k in ("center", "half_angle", "start_direction")}
    cx, cy = map(q, meta["center"])
    c, s = map(q, meta["half_angle"])
    a, b = map(q, meta["start_direction"])
    radius = q(case["radius"])
    sign = 1 if case["side"] == "left" else -1
    new_radius = radius - sign * q(case["offset_mm"])
    mid = (c * a - s * b, s * a + c * b)
    ec, es = c*c - s*s, 2*c*s
    end = (ec*a - es*b, es*a + ec*b)
    bezier = [[cx + radius*a, cy + radius*b, F(1)],
              [c*cx + new_radius*mid[0], c*cy + new_radius*mid[1], c],
              [cx + new_radius*end[0], cy + new_radius*end[1], F(1)]]
    # The first and last source controls also need the offset radius.
    bezier[0] = [cx + new_radius*a, cy + new_radius*b, F(1)]
    bezier[2] = [cx + new_radius*end[0], cy + new_radius*end[1], F(1)]
    controls = degree_elevate(bezier, degree)
    knots = [F(v) for v in case["knots"]]
    base = F(case["domain"][0]); finish = F(case["domain"][1])
    # Starting at one Bezier span, rebuild the specified knot multiplicities.
    knots0 = [base] * (degree + 1) + [finish] * (degree + 1)
    for knot in sorted(set(knots[degree + 1:-degree - 1])):
        for _ in range(degree):
            knots0, controls = insert_knot(degree, knots0, controls, knot)
    spans = []
    for index in range(degree, len(controls)):
        lo, hi = knots0[index], knots0[index + 1]
        if lo < hi:
            spans.append({"source_span_index": len(spans), "interval": [lo, hi],
                          "controls": controls[index-degree:index+1]})
    return spans


def validate_case(case):
    p = case["degree"]
    knots = [q(v) for v in case["knots"]]
    controls = [[q(v) for v in row] for row in case["controls"]]
    if p not in (2, 3, 5):
        raise ValueError(f"{case['source_id']}: expected degree 2, 3 or 5")
    if len(knots) != len(controls) + p + 1:
        raise ValueError(f"{case['source_id']}: knot/control count mismatch")
    if any(knots[i] > knots[i + 1] for i in range(len(knots) - 1)):
        raise ValueError(f"{case['source_id']}: knot vector is not nondecreasing")
    if knots[:p + 1] != [knots[0]] * (p + 1) or knots[-p - 1:] != [knots[-1]] * (p + 1):
        raise ValueError(f"{case['source_id']}: expected clamped endpoints")
    if any(row[2] <= 0 for row in controls):
        raise ValueError(f"{case['source_id']}: source weights must be strictly positive")
    if len({row[2] for row in controls}) < 2:
        raise ValueError(f"{case['source_id']}: source weights are not nonuniform")
    distinct = sorted(set(knots))
    intervals = [b-a for a,b in zip(distinct,distinct[1:])]
    if len(set(intervals)) < 2:
        raise ValueError(f"{case['source_id']}: expected nonuniform knot spacing")
    spans = extract_bezier_spans(case)
    expected_intervals = [[a,b] for a,b in zip(distinct,distinct[1:])]
    if [s["interval"] for s in spans] != expected_intervals:
        raise ValueError(f"{case['source_id']}: extracted knot intervals differ from source domains")
    if case.get("curve_class") in ("rational-circle", "closed-rational-circle"):
        center = tuple(map(q, case["center"]))
        radius = q(case["radius"])
        if not all(prove_circle_span(s["controls"], center, radius) for s in spans):
            raise AssertionError(f"{case['source_id']}: exact homogeneous circle identity failed")
    if case.get("closed_source"):
        start = evaluate_nurbs(case, q(case["domain"][0]))[0]
        end = evaluate_nurbs(case, q(case["domain"][1]))[0]
        if start != end:
            raise AssertionError(f"{case['source_id']}: declared closed source is not geometrically closed")
    return spans


def check_case(case):
    spans = validate_case(case)
    p = case["degree"]
    continuity = {q(item["value"]): item for item in case["continuity_at_knots"]}
    for knot, info in continuity.items():
        if info["nominal_continuity"] != p - info["multiplicity"]:
            raise AssertionError(f"{case['source_id']}: wrong knot continuity metadata")
        left = next(s for s in spans if s["interval"][1] == knot)
        right = next(s for s in spans if s["interval"][0] == knot)
        for order in range(info["nominal_continuity"] + 1):
            left_jet = bezier_endpoint_jet(left["controls"], left["interval"], order, at_right=True)
            right_jet = bezier_endpoint_jet(right["controls"], right["interval"], order, at_right=False)
            if left_jet != right_jet:
                raise AssertionError(f"{case['source_id']}: source is not C{order} at knot {knot}")
    # The B-spline and its independently extracted Bezier spans must be the
    # same rational curve at all interior rational stations of every span.
    source_checks = []
    for span in spans:
        lo, hi = span["interval"]
        # The projective cross-products have degree at most 2p. Equality at
        # 2p+1 distinct rational stations therefore establishes span identity.
        # All are interior, avoiding ambiguity at repeated-knot one-sided jets.
        local_stations = [F(j, 2*p+2) for j in range(1, 2*p+2)]
        for local in local_stations:
            parameter = lo + (hi - lo) * local
            point, _ = evaluate_nurbs(case, parameter)
            extracted = evaluate_bezier(span["controls"], local)
            if point != extracted:
                raise AssertionError(f"{case['source_id']}: Cox-de Boor/source extraction mismatch at {parameter}")
            source_checks.append(str(parameter))
    # Exact offset stations are evaluated from the full NURBS derivative, then
    # compared against an independently constructed circle-homothety net.
    offset_checks = []
    if case.get("curve_class") in ("rational-circle", "closed-rational-circle"):
        center = tuple(map(q, case["center"]))
        radius = q(case["radius"])
        for span in spans:
            lo, hi = span["interval"]
            for local in SAMPLES:
                parameter = lo + (hi-lo)*local
                actual = exact_offset_point(case, parameter)
                point, _ = evaluate_nurbs(case, parameter)
                analytic = (center[0] + (radius-q(case["offset_mm"]))*(point[0]-center[0])/radius,
                            center[1] + (radius-q(case["offset_mm"]))*(point[1]-center[1])/radius)
                if actual != analytic:
                    raise AssertionError(f"{case['source_id']}: rational NURBS offset mismatch at {parameter}")
                offset_checks.append(str(parameter))
    return {"source_id": case["source_id"], "degree": p,
            "span_count": len(spans), "continuities": [x["nominal_continuity"] for x in case["continuity_at_knots"]],
            "cox_de_boor_extraction_checks": len(source_checks),
            "nurbs_offset_fraction_checks": len(offset_checks),
            "source_intervals": [[str(a), str(b)] for a,b in (x["interval"] for x in spans)],
            "offset_identity_basis": "exact rational circle homothety compared with Cox-de Boor point and derivative" if offset_checks else "generic curve; native output checked against Cox-de Boor source"}


def mp_fraction(value):
    value = q(value)
    return mp.mpf(value.numerator) / value.denominator


def mp_basis(degree, knots, control_count, u):
    basis = [mp.mpf(1) if (knots[i] <= u < knots[i+1]) or
             (u == knots[-1] and i == control_count - 1) else mp.mpf(0)
             for i in range(len(knots)-1)]
    for p in range(1, degree+1):
        nxt = []
        for i in range(len(basis)-1):
            ld, rd = knots[i+p]-knots[i], knots[i+p+1]-knots[i+1]
            left = mp.mpf(0) if ld == 0 else (u-knots[i]) * basis[i] / ld
            right = mp.mpf(0) if rd == 0 else (knots[i+p+1]-u) * basis[i+1] / rd
            nxt.append(left+right)
        basis = nxt
    return basis


def mp_nurbs_offset(case, parameter):
    p = case["degree"]
    knots = list(map(mp.mpf, case["knots"]))
    controls = [[mp_fraction(v) for v in row] for row in case["controls"]]
    u = mp_fraction(parameter)
    basis = mp_basis(p, knots, len(controls), u)
    h = [sum(basis[i]*controls[i][j] for i in range(len(controls))) for j in range(3)]
    dknots = knots[1:-1]
    dcontrols = []
    for i in range(len(controls)-1):
        den = knots[i+p+1]-knots[i+1]
        dcontrols.append([mp.mpf(0) if den == 0 else p*(controls[i+1][j]-controls[i][j])/den for j in range(3)])
    dbasis = mp_basis(p-1, dknots, len(dcontrols), u)
    dh = [sum(dbasis[i]*dcontrols[i][j] for i in range(len(dcontrols))) for j in range(3)]
    xw,yw,w = h
    dxw,dyw,dw = dh
    px,py = xw/w,yw/w
    tx,ty = (dxw*w-xw*dw)/(w*w),(dyw*w-yw*dw)/(w*w)
    speed = mp.sqrt(tx*tx+ty*ty)
    if speed == 0:
        raise AssertionError(f"{case['source_id']}: zero tangent in high precision source oracle")
    sign = 1 if case["side"] == "left" else -1
    distance = mp_fraction(case["offset_mm"])
    return px-sign*distance*ty/speed, py+sign*distance*tx/speed


def mp_bezier_point(controls, local):
    rows = [[mp.mpf(v) for v in row] for row in controls]
    t = mp_fraction(local)
    while len(rows) > 1:
        rows = [[(1-t)*rows[i][j]+t*rows[i+1][j] for j in range(4)]
                for i in range(len(rows)-1)]
    xw,yw,zw,w = rows[0]
    if w <= 0:
        raise AssertionError("native output contains a nonpositive weight")
    return xw/w,yw/w


def fraction_bezier_point4(controls, local):
    rows = [[F(v) for v in row] for row in controls]
    t = F(local)
    while len(rows) > 1:
        rows = [[(1-t)*rows[i][j]+t*rows[i+1][j] for j in range(4)]
                for i in range(len(rows)-1)]
    xw,yw,zw,w = rows[0]
    if w <= 0:
        raise AssertionError("native output contains a nonpositive rational weight")
    return xw/w,yw/w


def rational_pair(value):
    if isinstance(value, list):
        return F(int(value[0]), int(value[1]))
    return F(value)


def check_native(native, cases, invalid_cases=()):
    """Check full schema and diagnostics against the original input NURBS."""
    if native.get("schema") != "planar-nurbs-offset-native-v1":
        raise AssertionError("native NURBS runner schema mismatch")
    expected = {c["source_id"]: c for c in [*cases, *invalid_cases]}
    results = native.get("results")
    if not isinstance(results, list) or native.get("case_count") != len(results):
        raise AssertionError("native case_count/results schema mismatch")
    by_id = {}
    for row in results:
        source_id = row.get("source_id")
        if source_id not in expected or source_id in by_id:
            raise AssertionError(f"unexpected or duplicate native source_id: {source_id}")
        by_id[source_id] = row
    if set(by_id) != set(expected):
        raise AssertionError(f"missing native outcomes: {sorted(set(expected)-set(by_id))}")
    mp.mp.dps = 70
    accepted = refused = diagnostics = 0
    orientation_checks = 0
    largest_error = mp.mpf(0)
    largest_bound = mp.mpf(0)
    detail = []
    invalid_ids = {c["source_id"] for c in invalid_cases}
    for source_id, case in expected.items():
        row = by_id[source_id]
        if row.get("degree") != case["degree"] or row.get("knots") != case["knots"] or row.get("controls") != case["controls"]:
            raise AssertionError(f"{source_id}: echoed source data/identity mismatch")
        if source_id in invalid_ids:
            if row.get("status") != "refused" or case["expected_refusal_contains"] not in row.get("refusal", ""):
                raise AssertionError(f"{source_id}: expected typed knot-multiplicity refusal")
            refused += 1
            detail.append({"source_id": source_id, "status": "refused", "refusal": row["refusal"]})
            continue
        if row.get("status") != "accepted":
            raise AssertionError(f"{source_id}: unexpected refusal {row.get('refusal')}")
        source_spans = validate_case(case)
        output_spans = row.get("spans")
        if not isinstance(output_spans, list) or len(output_spans) != len(source_spans):
            raise AssertionError(f"{source_id}: missing native source span(s)")
        indexed = {s["source_span_index"]: s for s in source_spans}
        previous_endpoint = None
        case_error = mp.mpf(0)
        case_diagnostics = 0
        kinds = {"exact": 0, "approx": 0}
        for index, output in enumerate(output_spans):
            if output.get("source_span_index") != index or output.get("source_interval") != indexed[index]["interval"]:
                raise AssertionError(f"{source_id}: source span index/domain was not preserved")
            kind = output.get("kind")
            if kind not in kinds:
                raise AssertionError(f"{source_id}: unsupported native kind {kind}")
            kinds[kind] += 1
            pieces = output.get("offset_spans")
            errors = output.get("span_error_bounds_mm")
            if not pieces or not isinstance(errors, list) or len(errors) != len(pieces):
                raise AssertionError(f"{source_id}: incomplete native output-span/error schema")
            lo,hi = map(q, output["source_interval"])
            partition = []
            for piece, err in zip(pieces, errors):
                a,b = map(rational_pair, piece["interval"])
                if not (lo <= a < b <= hi):
                    raise AssertionError(f"{source_id}: output domain escapes source knot interval")
                partition.append((a,b))
                controls = piece.get("controls")
                if len(controls) != piece.get("degree", -1)+1 or any(len(c) != 4 or int(c[3]) <= 0 or int(c[2]) != 0 for c in controls):
                    raise AssertionError(f"{source_id}: malformed output net or nonpositive weight")
                if previous_endpoint is not None:
                    if any(F(previous_endpoint[j], previous_endpoint[3]) != F(controls[0][j], controls[0][3]) for j in range(3)):
                        raise AssertionError(f"{source_id}: output trace gap at join")
                previous_endpoint = controls[-1]
                if kind == "exact" and err is not None:
                    raise AssertionError(f"{source_id}: exact span reports approximation error")
                if kind == "approx" and err is None:
                    raise AssertionError(f"{source_id}: approximation span omits its error bound")
                bound = F(0) if err is None else rational_pair(err)
                if bound < 0 or bound > q(case["max_deviation_mm"]):
                    raise AssertionError(f"{source_id}: reported bound exceeds request")
                largest_bound = max(largest_bound, mp_fraction(bound))
                for local in (F(j, 16) for j in range(17)):
                    parameter = a+(b-a)*local
                    if kind == "exact" and case.get("curve_class") != "generic-rational":
                        target = exact_offset_point(case, parameter)
                        value = fraction_bezier_point4(controls, local)
                        error_sq = (target[0]-value[0])**2+(target[1]-value[1])**2
                        if error_sq > bound*bound:
                            raise AssertionError(f"{source_id}: exact Fraction offset exceeds reported bound")
                        error = mp.sqrt(mp_fraction(error_sq))
                    else:
                        target = mp_nurbs_offset(case, parameter)
                        value = mp_bezier_point(controls, local)
                        error = mp.sqrt((target[0]-value[0])**2+(target[1]-value[1])**2)
                        if error > mp_fraction(bound)+mp.mpf("1e-45"):
                            raise AssertionError(f"{source_id}: high-precision diagnostic exceeds per-span bound")
                    case_error = max(case_error,error)
                    case_diagnostics += 1
            if not partition or partition[0][0] != lo or partition[-1][1] != hi or any(partition[i][1] != partition[i+1][0] for i in range(len(partition)-1)):
                raise AssertionError(f"{source_id}: offset span coverage has a gap or overlap")
            total_bound = rational_pair(output["bound_mm"])
            if total_bound < 0 or total_bound > q(case["max_deviation_mm"]):
                raise AssertionError(f"{source_id}: source-span bound exceeds request")
        if case.get("closed_source"):
            start = output_spans[0]["offset_spans"][0]["controls"][0]
            end = output_spans[-1]["offset_spans"][-1]["controls"][-1]
            if any(F(start[j],start[3]) != F(end[j],end[3]) for j in range(3)):
                raise AssertionError(f"{source_id}: closed seam was not preserved")
        accepted += 1
        diagnostics += case_diagnostics
        largest_error = max(largest_error,case_error)
        detail.append({"source_id": source_id,"status":"accepted","span_count":len(output_spans),
                       "kind_counts":kinds,"diagnostic_points":case_diagnostics,
                       "max_diagnostic_error_mm":mp.nstr(case_error,18)})
    # Reversing a closed planar source and swapping left/right must preserve
    # the geometric offset. This is exact Fraction comparison, independent of
    # the source labels and native construction path.
    pairs = (("closed-circle-p3-forward", "closed-circle-p3-reverse"),
             ("closed-circle-p5-forward", "closed-circle-p5-reverse"))
    for forward_id, reverse_id in pairs:
        if forward_id not in by_id or reverse_id not in by_id:
            continue
        forward, reverse = by_id[forward_id], by_id[reverse_id]
        if forward.get("status") != "accepted" or reverse.get("status") != "accepted":
            raise AssertionError("closed orientation pair was not both accepted")
        fs, rs = forward["spans"], reverse["spans"]
        if len(fs) != len(rs):
            raise AssertionError("closed orientation pair has different source-span counts")
        for i, reverse_source in enumerate(rs):
            forward_source = fs[len(fs)-1-i]
            rp = reverse_source["offset_spans"]
            fp = forward_source["offset_spans"]
            if len(rp) != 1 or len(fp) != 1:
                raise AssertionError("closed orientation comparison expects one output piece per exact source span")
            for local in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
                rpoint = fraction_bezier_point4(rp[0]["controls"], local)
                fpoint = fraction_bezier_point4(fp[0]["controls"], 1-local)
                if rpoint != fpoint:
                    raise AssertionError("reversal plus left/right swap changed exact offset geometry")
                orientation_checks += 1
    return {"accepted":accepted,"typed_refused":refused,"diagnostic_points":diagnostics,
            "orientation_invariance_checks":orientation_checks,
            "largest_diagnostic_error_mm":mp.nstr(largest_error,18),
            "largest_reported_per_span_bound_mm":mp.nstr(largest_bound,18),
            "details":detail,
            "note":"high-precision sampling is diagnostic and does not replace the native whole-span certificate"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--corpus", default=str(CORPUS))
    parser.add_argument("--output", help="write independent source audit JSON")
    parser.add_argument("--native", help="native public-API runner JSON to validate")
    args = parser.parse_args()
    payload = json.loads(Path(args.corpus).read_text())
    results = [check_case(case) for case in payload["cases"]]
    report = {"schema": "planar-nurbs-offset-source-oracle-v1", "seed": payload["seed"],
              "cases": results, "native_results_checked": False,
              "sampling_used_for_exact_source_identity": False}
    if args.native:
        report["native_results_checked"] = check_native(
            json.loads(Path(args.native).read_text()), payload["cases"],
            payload.get("invalid_cases", []))
    rendered = json.dumps(report, indent=2) + "\n"
    if args.output:
        Path(args.output).write_text(rendered)
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()
