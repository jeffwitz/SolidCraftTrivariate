#!/usr/bin/env python3
"""Independent planar rational-curve offset oracle.

The Fraction checks are exact at rational parameter stations for lines,
rational conics, and Pythagorean-hodograph curves. The mpmath comparison is a
high-precision diagnostic for reported approximations; it is not a deviation
certificate and must never be used as an admission predicate.

Input corpus: offset_corpus.json. Native results use schema
planar-offset-native-results-v1 with a cases array, as produced by
run_edge_offset_native.py. Exact controls are homogeneous [xw,yw,zw,w]
and use the source's normalized [0,1] parameter.
Exact cases are checked algebraically. General cases may produce a certified
approximation or an explicit typed refusal; dense comparison remains diagnostic.
"""
from __future__ import annotations

import argparse
import json
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path

import mpmath as mp


ROOT = Path(__file__).resolve().parent
CORPUS = ROOT / "offset_corpus.json"
SAMPLE_PARAMETERS = [F(0), F(1, 8), F(1, 4), F(1, 2), F(3, 4), F(7, 8), F(1)]
DENSE_DIAGNOSTIC_INTERVALS = 2048


def rat(value):
    return F(value)


def fp(value):
    return mp.mpf(value.numerator) / value.denominator


def mp_rat(value):
    value = F(value)
    return fp(value)


def bernstein(ctrl, t):
    """Exact de Casteljau evaluation of scalar/vector Bernstein data."""
    rows = [list(row) if isinstance(row, (list, tuple)) else [row] for row in ctrl]
    n = len(rows) - 1
    for level in range(n):
        rows = [[(1 - t) * a + t * b for a, b in zip(rows[i], rows[i + 1])]
                for i in range(len(rows) - 1)]
    return rows[0]


def derivative_controls(ctrl):
    degree = len(ctrl) - 1
    return [[degree * (b - a) for a, b in zip(ctrl[i], ctrl[i + 1])]
            for i in range(degree)]


def trim(poly):
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def poly_add(a, b, sign=1):
    out = [F(0)] * max(len(a), len(b))
    for i, value in enumerate(a):
        out[i] += value
    for i, value in enumerate(b):
        out[i] += sign * value
    return trim(out)


def poly_mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return trim(out)


def poly_derivative(poly):
    return trim([i * poly[i] for i in range(1, len(poly))] or [F(0)])


def bernstein_to_power(values):
    degree = len(values) - 1
    return trim([F(comb(degree, k)) * sum(
        F((-1) ** (k - i) * comb(k, i)) * values[i] for i in range(k + 1))
        for k in range(degree + 1)])


def polynomial_square_root(poly):
    """Return an exact rational square root polynomial, or None."""
    p = trim(list(poly))
    first = next((i for i, c in enumerate(p) if c), len(p))
    if first == len(p):
        return [F(0)]
    if first % 2:
        return None
    if first:
        rest = polynomial_square_root(p[first:])
        return None if rest is None else [F(0)] * (first // 2) + rest
    if (len(p) - 1) % 2:
        return None
    degree = (len(p) - 1) // 2
    q0 = sqrt_fraction(p[0])
    if q0 is None:
        return None
    q = [q0]
    for k in range(1, degree + 1):
        known = sum(q[i] * q[k - i] for i in range(1, k))
        q.append((p[k] - known) / (2 * q0))
    return q if trim(poly_mul(q, q)) == p else None


def hodograph_speed_square(case):
    if "controls" not in case:
        return None
    h = [[rat(v) for v in p] for p in case["controls"]]
    x = bernstein_to_power([p[0] for p in h])
    y = bernstein_to_power([p[1] for p in h])
    w = bernstein_to_power([p[3] for p in h])
    dx = poly_add(poly_mul(poly_derivative(x), w), poly_mul(x, poly_derivative(w)), -1)
    dy = poly_add(poly_mul(poly_derivative(y), w), poly_mul(y, poly_derivative(w)), -1)
    return poly_add(poly_mul(dx, dx), poly_mul(dy, dy))


def has_rational_normal(case):
    square = hodograph_speed_square(case)
    return square is not None and polynomial_square_root(square) is not None


def rational_value_and_derivative(controls, t):
    h = [[rat(v) for v in p] for p in controls]
    p = bernstein(h, t)
    dh = bernstein(derivative_controls(h), t)
    if len(p) != 4 or p[2] != 0:
        raise ValueError("planar controls use homogeneous [xw,yw,0,w]")
    w = p[3]
    point = (p[0] / w, p[1] / w)
    deriv = ((dh[0] * w - p[0] * dh[3]) / (w * w),
             (dh[1] * w - p[1] * dh[3]) / (w * w))
    return point, deriv


def sqrt_fraction(value):
    if value < 0:
        return None
    a, b = isqrt(value.numerator), isqrt(value.denominator)
    return F(a, b) if a * a == value.numerator and b * b == value.denominator else None


def exact_source(case, t):
    if "controls" in case:
        return rational_value_and_derivative(case["controls"], t)
    # PH entry records the polynomial hodograph coefficients in ascending order.
    cx = [rat(x) for x in case["power_derivative"]["x"]]
    cy = [rat(y) for y in case["power_derivative"]["y"]]
    def poly(c):
        return sum(a * t ** i for i, a in enumerate(c))
    dx, dy = poly(cx), poly(cy)
    x = sum(a * t ** (i + 1) / (i + 1) for i, a in enumerate(cx))
    y = sum(a * t ** (i + 1) / (i + 1) for i, a in enumerate(cy))
    return (x, y), (dx, dy)


def exact_offset_point(case, t):
    point, tangent = exact_source(case, t)
    norm = sqrt_fraction(tangent[0] ** 2 + tangent[1] ** 2)
    if norm is None or norm == 0:
        raise ValueError(f"{case['id']}: normal is not rational/nonzero at t={t}")
    distance = rat(case["offset"])
    sign = 1 if case.get("orientation", "left") == "left" else -1
    normal = (-sign * tangent[1] / norm, sign * tangent[0] / norm)
    return (point[0] + distance * normal[0], point[1] + distance * normal[1])


def exact_candidate_point(controls, t):
    point, _ = rational_value_and_derivative(controls, t)
    return point


def split_homogeneous(controls, t):
    rows = [[rat(v) for v in row] for row in controls]
    left, right = [rows[0]], [rows[-1]]
    while len(rows) > 1:
        rows = [[(1 - t) * a + t * b for a, b in zip(rows[i], rows[i + 1])]
                for i in range(len(rows) - 1)]
        left.append(rows[0])
        right.append(rows[-1])
    return left, list(reversed(right))


def restrict_homogeneous(controls, t0, t1):
    if t0 == 0 and t1 == 1:
        return [[rat(v) for v in row] for row in controls]
    if t0 == 1:
        raise ValueError("cannot restrict Bezier span to zero width")
    _, suffix = split_homogeneous(controls, t0)
    local_end = (t1 - t0) / (1 - t0)
    prefix, _ = split_homogeneous(suffix, local_end)
    return prefix


def elevate_homogeneous(controls, target_degree):
    rows = [[rat(v) for v in row] for row in controls]
    while len(rows) - 1 < target_degree:
        degree = len(rows) - 1
        elevated = [rows[0]]
        for i in range(1, degree + 1):
            elevated.append([F(i, degree + 1) * rows[i - 1][k] +
                             F(degree + 1 - i, degree + 1) * rows[i][k]
                             for k in range(4)])
        elevated.append(rows[-1])
        rows = elevated
    return rows


def assert_projectively_equal_controls(actual, expected, case_id):
    actual = [[rat(v) for v in row] for row in actual]
    expected = [[rat(v) for v in row] for row in expected]
    degree = max(len(actual), len(expected)) - 1
    if any(len(a) != 4 for a in actual) or any(len(a) != 4 for a in expected):
        raise AssertionError(f"{case_id}: exact span homogeneous dimension changed")
    actual = elevate_homogeneous(actual, degree)
    expected = elevate_homogeneous(expected, degree)
    pivot = next(((a, b) for row_a, row_b in zip(actual, expected)
                  for a, b in zip(row_a, row_b) if b != 0), None)
    if pivot is None or pivot[1] == 0:
        raise AssertionError(f"{case_id}: no projective comparison pivot")
    factor = pivot[0] / pivot[1]
    if any(a != factor * b for row_a, row_b in zip(actual, expected)
           for a, b in zip(row_a, row_b)):
        raise AssertionError(f"{case_id}: exact output controls do not match rational restriction")


def exact_reported_point(case, result, t):
    if result.get("spans"):
        domain = tuple(map(rat, case["domain"]))
        parameter = domain[0] + (domain[1] - domain[0]) * t
        for span in result["spans"]:
            lo, hi = map(rat, span["interval"])
            if lo <= parameter <= hi:
                local = (parameter - lo) / (hi - lo)
                return exact_candidate_point(span["controls"], local)
        raise AssertionError(f"{case['id']}: no exact output span at source parameter {parameter}")
    controls = result.get("exact_controls")
    if controls is None:
        raise AssertionError(f"{case['id']}: exact native result has no controls")
    return exact_candidate_point(controls, t)


def assert_reported_exact_controls(case, result):
    expected = case.get("exact_offset_controls")
    if expected is None:
        return
    domain = tuple(map(rat, case["domain"]))
    spans = result.get("spans") or [{"interval": [str(domain[0]), str(domain[1])],
                                      "controls": result.get("exact_controls")}]
    for span in spans:
        lo, hi = map(rat, span["interval"])
        t0 = (lo - domain[0]) / (domain[1] - domain[0])
        t1 = (hi - domain[0]) / (domain[1] - domain[0])
        expected_span = restrict_homogeneous(expected, t0, t1)
        assert_projectively_equal_controls(span["controls"], expected_span, case["id"])


def mp_eval(controls, t):
    c = [[mp_rat(v) for v in row] for row in controls]
    for k in range(len(c) - 1):
        c = [[(1 - t) * a + t * b for a, b in zip(c[i], c[i + 1])]
             for i in range(len(c) - 1)]
    if c[0][2] != 0:
        raise ValueError("candidate is not planar")
    return c[0][0] / c[0][3], c[0][1] / c[0][3]


def mp_source(case, t):
    if "controls" in case:
        controls = [[mp_rat(v) for v in row] for row in case["controls"]]
        deriv = [[(len(controls) - 1) * (controls[i + 1][j] - controls[i][j])
                  for j in range(4)] for i in range(len(controls) - 1)]
        def casteljau(rows):
            rows = [r[:] for r in rows]
            while len(rows) > 1:
                rows = [[(1 - t) * a + t * b for a, b in zip(rows[i], rows[i + 1])]
                        for i in range(len(rows) - 1)]
            return rows[0]
        h, dh = casteljau(controls), casteljau(deriv)
        x, y, z, w = h
        if z != 0:
            raise ValueError("source is not planar")
        dx = (dh[0] * w - x * dh[3]) / (w * w)
        dy = (dh[1] * w - y * dh[3]) / (w * w)
        return (x / w, y / w), (dx, dy)
    def poly(values):
        return sum(mp_rat(a) * t ** i
                   for i, a in enumerate(case["power_derivative"][values]))
    dx, dy = poly("x"), poly("y")
    x = sum(mp_rat(a) * t ** (i + 1) / (i + 1)
            for i, a in enumerate(case["power_derivative"]["x"]))
    y = sum(mp_rat(a) * t ** (i + 1) / (i + 1)
            for i, a in enumerate(case["power_derivative"]["y"]))
    return (x, y), (dx, dy)


def mp_offset(case, t):
    point, tangent = mp_source(case, t)
    speed = mp.sqrt(tangent[0] ** 2 + tangent[1] ** 2)
    if speed == 0:
        raise ValueError(f"{case['id']}: zero tangent at t={t}")
    sign = 1 if case.get("orientation", "left") == "left" else -1
    d = mp_rat(case["offset"])
    return point[0] - sign * d * tangent[1] / speed, point[1] + sign * d * tangent[0] / speed


def load_results(path):
    if path is None:
        return {}
    payload = json.loads(Path(path).read_text())
    if payload.get("schema") != "planar-offset-native-results-v1" or not isinstance(payload.get("cases"), list):
        raise ValueError("native results must use planar-offset-native-results-v1 with a cases array")
    rows = payload["cases"]
    keyed = {item["case_id"]: item for item in rows}
    if len(keyed) != len(rows):
        raise ValueError("native results contain duplicate case ids")
    return keyed


def validate_case(case):
    domain = [rat(x) for x in case["domain"]]
    if len(domain) != 2 or domain[0] >= domain[1]:
        raise ValueError(f"{case['id']}: parameter domain must be strictly increasing")
    if case.get("degree") + 1 != len(case.get("controls", case.get("exact_offset_controls", []))) \
            and "controls" in case:
        raise ValueError(f"{case['id']}: degree/control count mismatch")
    if "controls" in case and any(rat(row[2]) != 0 for row in case["controls"]):
        raise ValueError(f"{case['id']}: expected planar homogeneous z=0 controls")
    if "controls" in case and not case.get("expected_refusal") and any(rat(row[3]) <= 0 for row in case["controls"]):
        raise ValueError(f"{case['id']}: expected positive weights")
    if "controls" in case and not case.get("expected_refusal") and bool(case.get("exact")) != has_rational_normal(case):
        raise ValueError(f"{case['id']}: frozen exactness label disagrees with rational hodograph-square test")


def check_approximation_dense(case, approximation):
    """High precision sampled comparison; diagnostic, never a certificate."""
    spans = approximation.get("spans", [])
    if not spans:
        raise AssertionError(f"{case['id']}: approximation has no spans")
    domain = tuple(map(rat, case["domain"]))
    parsed = sorted((rat(span["interval"][0]), rat(span["interval"][1]), span)
                    for span in spans)
    if parsed[0][0] != domain[0] or parsed[-1][1] != domain[1]:
        raise AssertionError(f"{case['id']}: approximation span domains do not cover source domain")
    for left, right in zip(parsed, parsed[1:]):
        if left[1] != right[0]:
            raise AssertionError(f"{case['id']}: gap or overlap in approximation span domains")
    span_bounds = []
    for lo, hi, span in parsed:
        if len(span.get("controls", [])) != span.get("degree", -1) + 1:
            raise AssertionError(f"{case['id']}: approximation degree/control count mismatch")
        if not span.get("error_bound_mm"):
            raise AssertionError(f"{case['id']}: approximation span omitted its certified error bound")
        if any(rat(row[2]) != 0 or rat(row[3]) <= 0 for row in span["controls"]):
            raise AssertionError(f"{case['id']}: approximation controls must be planar with positive weights")
        span_bound = rat(span["error_bound_mm"])
        span_bounds.append(span_bound)
        if span_bound > rat(approximation["reported_bound_mm"]):
            raise AssertionError(f"{case['id']}: span error bound exceeds whole-span reported bound")
    mp.mp.dps = 80
    maximum = mp.mpf(0)
    span_checks = [0] * len(parsed)
    span_maxima = [mp.mpf(0)] * len(parsed)

    def sample_at(index, parameter, local):
        nonlocal maximum
        domain_parameter = (parameter - domain[0]) / (domain[1] - domain[0])
        target = mp_offset(case, fp(domain_parameter))
        candidate = mp_eval(parsed[index][2]["controls"], fp(local))
        distance = mp.sqrt((target[0] - candidate[0]) ** 2 + (target[1] - candidate[1]) ** 2)
        maximum = max(maximum, distance)
        span_maxima[index] = max(span_maxima[index], distance)
        span_checks[index] += 1

    for i in range(DENSE_DIAGNOSTIC_INTERVALS + 1):
        t = F(i, DENSE_DIAGNOSTIC_INTERVALS)
        parameter = domain[0] + (domain[1] - domain[0]) * t
        index = next((j for j, (lo, hi, _) in enumerate(parsed)
                      if lo <= parameter <= hi), None)
        if index is None:
            raise AssertionError(f"{case['id']}: no approximation span at parameter {parameter}")
        lo, hi, _ = parsed[index]
        local = fp((parameter - lo) / (hi - lo))
        sample_at(index, parameter, (parameter - lo) / (hi - lo))
    # Always probe every output span at both endpoints and its midpoint, even
    # when the global parameter grid would undersample a very short span.
    for index, (lo, hi, span) in enumerate(parsed):
        for parameter in (lo, (lo + hi) / 2, hi):
            sample_at(index, parameter, (parameter - lo) / (hi - lo))
        start = rational_value_and_derivative(span["controls"], F(0))[0]
        end = rational_value_and_derivative(span["controls"], F(1))[0]
        if index:
            previous_end = rational_value_and_derivative(parsed[index - 1][2]["controls"], F(1))[0]
            if start != previous_end:
                raise AssertionError(f"{case['id']}: adjacent approximation spans do not meet C0 exactly")
    bound = mp_rat(approximation["reported_bound_mm"])
    requested = case.get("approximation_budget_mm")
    if requested is not None and rat(approximation["reported_bound_mm"]) > rat(requested):
        raise AssertionError(f"{case['id']}: reported bound exceeds requested approximation budget")
    within = maximum <= bound
    if not within:
        raise AssertionError(f"{case['id']}: sampled deviation {mp.nstr(maximum, 30)} exceeds reported bound {mp.nstr(bound, 30)}")
    for index, span_max in enumerate(span_maxima):
        if span_max > mp_rat(span_bounds[index]):
            raise AssertionError(f"{case['id']}: samples on span {index} exceed its reported bound")
    return {"sampled_max_corresponding_distance_mm": mp.nstr(maximum, 30),
            "reported_bound_mm": mp.nstr(bound, 30), "sample_count": sum(span_checks),
            "global_uniform_sample_count": DENSE_DIAGNOSTIC_INTERVALS + 1,
            "samples_by_span": span_checks,
            "sampled_max_by_span_mm": [mp.nstr(x, 30) for x in span_maxima],
            "reported_span_bounds_mm": [f"{x.numerator}/{x.denominator}" for x in span_bounds],
            "within_bound_at_samples": True,
            "is_certificate": False}


def check_case(case, result=None):
    validate_case(case)
    checks = []
    if result is not None:
        expected_refusal = case.get("expected_refusal")
        expected_kind = "Exact" if case.get("exact") else case.get("expected_outcome")
        if expected_kind and result.get("kind") != expected_kind:
            raise AssertionError(f"{case['id']}: expected native {expected_kind}, got {result.get('kind')}")
        if not case.get("exact") and not expected_refusal and result.get("kind") not in ("CertifiedApproximation", "Refused"):
            raise AssertionError(f"{case['id']}: expected a certified approximation or typed refusal, got {result.get('kind')}")
        if expected_refusal and result.get("kind") != "Refused":
            raise AssertionError(f"{case['id']}: expected typed refusal {expected_refusal}, got {result.get('kind')}")
        if expected_refusal and result.get("reason") != expected_refusal:
            raise AssertionError(f"{case['id']}: expected typed refusal {expected_refusal}, got {result.get('reason')}")
        if expected_refusal and result.get("exact_reason", expected_refusal) != expected_refusal:
            raise AssertionError(f"{case['id']}: exact path returned {result.get('exact_reason')}, expected {expected_refusal}")
    if case.get("exact"):
        if result and result.get("exact_controls") is None and not result.get("spans"):
            raise AssertionError(f"{case['id']}: exact native result has no controls to compare")
        candidate = case.get("exact_offset_controls")
        if result:
            assert_reported_exact_controls(case, result)
        for t in SAMPLE_PARAMETERS:
            expected = exact_offset_point(case, t)
            for label, controls in (("corpus", candidate),):
                if controls is not None:
                    actual = exact_candidate_point(controls, t)
                    if expected != actual:
                        raise AssertionError(f"{case['id']}: {label} exact sample mismatch at {t}: {actual} != {expected}")
            if result:
                parameter = tuple(map(rat, case["domain"]))[0] + \
                    (tuple(map(rat, case["domain"]))[1] - tuple(map(rat, case["domain"]))[0]) * t
                expected = exact_offset_point(case, t)
                actual = exact_reported_point(case, result, t)
                if actual != expected:
                    raise AssertionError(f"{case['id']}: reported exact sample mismatch at u={parameter}: {actual} != {expected}")
            checks.append(str(t))
    if result and result.get("kind") == "CertifiedApproximation" and not result.get("approximation"):
        raise AssertionError(f"{case['id']}: certified approximation omitted bound/domain/span data")
    diagnostic = check_approximation_dense(case, result["approximation"]) if result and result.get("approximation") else None
    return {"id": case["id"], "exact_rational_sample_parameters": checks,
            "approximation_diagnostic": diagnostic}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--corpus", default=str(CORPUS))
    parser.add_argument("--results", help="optional candidate offsets and reported epsilon JSON")
    parser.add_argument("--output", help="write JSON report here; stdout otherwise")
    args = parser.parse_args()
    corpus = json.loads(Path(args.corpus).read_text())
    results = load_results(args.results)
    if args.results:
        expected_ids = {case["id"] for case in corpus["cases"] + corpus.get("refusal_cases", [])
                        if "controls" in case}
        observed_ids = set(results)
        if observed_ids != expected_ids:
            missing, extra = sorted(expected_ids - observed_ids), sorted(observed_ids - expected_ids)
            raise AssertionError(f"native result coverage mismatch; missing={missing}, extra={extra}")
    all_cases = corpus["cases"] + corpus.get("refusal_cases", [])
    rows = [check_case(case, results.get(case["id"])) for case in all_cases]
    report = {"schema": "planar-offset-oracle-report-v1", "corpus_seed": corpus["seed"],
              "precision_decimal_digits": 80, "sampling_is_diagnostic_only": True,
              "cases": rows}
    rendered = json.dumps(report, indent=2) + "\n"
    if args.output:
        Path(args.output).write_text(rendered)
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()
