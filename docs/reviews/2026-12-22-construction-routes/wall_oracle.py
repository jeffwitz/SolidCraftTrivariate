"""Exact trace identities for the historical, straight through-section probes only."""

from collections import Counter, defaultdict
from fractions import Fraction as Q


def basis(knots, degree, t):
    n = len(knots) - degree - 1
    assert knots[degree] <= t <= knots[n]
    if t == knots[n]:
        return [Q(i == n - 1) for i in range(n)]
    row = [Q(a <= t < b) for a, b in zip(knots, knots[1:])]
    for k in range(1, degree + 1):
        frac = [(t - a) / (b - a) if a != b else Q(0) for a, b in zip(knots, knots[k:])]
        row = [
            frac[i] * row[i] + (1 - frac[i + 1]) * row[i + 1]
            for i in range(len(row) - 1)
        ]
    assert sum(row) == 1 and min(row) >= 0
    return row


def point(curve, t):
    coeff = basis(curve["knots"], curve["degree"], Q(t))
    controls = curve["controls"]
    assert len(coeff) == len(controls)
    *p, w = [sum(b * x for b, x in zip(coeff, row)) for row in zip(*controls)]
    assert w > 0
    return tuple(x / w for x in p)


def wall(parent, face, height):
    degrees = parent["degrees"]
    if "region" in face:
        knots = [[Q(*q) for q in row] for row in parent["knots"]]
        region = face["region"]
        axis, upper = region["axis"], region["upper"]
        (lo, hi), z = [[Q(*x) for x in pair] for pair in region["domain"]]
        assert z == [0, 1]
    else:
        knots = [[Q(0)] * (d + 1) + [Q(1)] * (d + 1) for d in degrees]
        side = face["side"]
        axis, upper = "uv".index(side[0]), side[1] == "1"
        lo, hi = Q(0), Q(1)
    shape = [len(k) - d - 1 for k, d in zip(knots, degrees)]
    assert shape == parent.get("shape", shape)
    assert axis in (0, 1) and 0 <= lo < hi <= 1 and degrees[2] == 1
    for k, d in zip(knots, degrees):
        assert (
            k == sorted(k)
            and k[: 1 + d] == [0] * (1 + d)
            and k[-1 - d :] == [1] * (1 + d)
        )
        assert all(k.count(t) <= d for t in set(k) - {0, 1})
    vary = 1 - axis
    offset = (shape[axis] - 1 if upper else 0) * (shape[1] if axis == 0 else 1)
    stride = shape[1] if vary == 0 else 1
    xy = []
    for i in range(shape[vary]):
        first = (offset + i * stride) * shape[2]
        # Prove this entire control column, not just its endpoints, lifts
        # the same weighted planar point to the prescribed physical heights.
        x, y, _, w = parent["controls"][first]
        assert w > 0
        for j, t in enumerate(knots[2][1:-1]):
            assert parent["controls"][first + j] == [x, y, height * t * w, w]
        xy.append([x, y, w])
    curve = dict(degree=degrees[vary], knots=knots[vary], controls=xy)
    return curve, lo, hi, sorted({lo, hi} | {x for x in knots[vary] if lo < x < hi})


def chord_coordinate(segment, p):
    (x, y), (u, v) = segment
    assert (u - x) * (p[1] - y) == (v - y) * (p[0] - x)
    t = (p[0] - x) / (u - x) if x != u else (p[1] - y) / (v - y)
    assert 0 <= t <= 1
    return t


def restriction(source, span, trace):
    curve, lo, hi, knots = trace
    if span:
        a, b = [
            Q(x["numerator"], x["denominator"]) for x in span["oriented_subinterval"]
        ]
        assert span["entity_id"] == source["id"]
        left, right = sorted(set(source["knots"]))[span["source_span_index"] :][:2]
        assert left <= min(a, b) < max(a, b) <= right
        # Distinct exact arguments exceeding the cross-product degree
        # determine the identity separately on every nonzero knot span.
        n = curve["degree"] + source["degree"] + 1
        for left, right in zip(knots, knots[1:]):
            for i in range(1, n + 1):
                t = left + (right - left) * Q(i, n + 1)
                u = a + (b - a) * (t - lo) / (hi - lo)
                assert point(curve, t) == point(source, u)
        return a, b
    # These straight sides use linear or quadratic spans. Reconstruct the
    # homogeneous middle pole and require ordered projections on the line.
    assert curve["degree"] in (1, 2)
    fractions = []
    for left, right in zip(knots, knots[1:]):
        pts = [point(curve, t) for t in (left, (left + right) / 2, right)]
        a, m, b = [chord_coordinate(source, p) for p in pts]
        assert min(a, b) < m < max(a, b)
        if curve["degree"] == 2:

            def weight(t):
                return sum(
                    c * p[2]
                    for c, p in zip(basis(curve["knots"], 2, t), curve["controls"])
                )

            wl, wm, wh = map(weight, (left, (left + right) / 2, right))
            w = 4 * wm - wl - wh
            assert w > 0 and min(a, b) <= (4 * wm * m - wl * a - wh * b) / w <= max(
                a, b
            )
        fractions.extend([a, b])
    assert sorted(fractions) in (fractions, fractions[::-1])
    return fractions[0], fractions[-1]


def check_walls(recipe, model):
    height = recipe["height_mm"]
    sources = {}
    expected = {}
    for i, loop in enumerate([recipe["outer"]] + recipe["operations"]):
        op = loop.get("operation_id", recipe["base_operation_id"])
        role = "through_wall" if i else "lateral"
        for entity in loop.get("nurbs_entities", []):
            k = (op, entity["id"], role)
            sources[k] = entity
            knots = sorted(set(entity["knots"]))
            for j, pair in enumerate(zip(knots, knots[1:])):
                expected[k, j] = pair
        vertices = loop.get("vertices", [])
        for j, name in enumerate(loop.get("entity_ids", [])):
            k = (op, name, role)
            sources[k] = vertices[j], vertices[(j + 1) % len(vertices)]
            expected[k, None] = (0, 1)
    s = model.get("body", model)
    parents = {b["id"]: b for b in s.get("parents", s.get("blocks"))}
    used = defaultdict(list)
    caps = set()
    count = Counter()
    for face in s.get("boundary_regions", s.get("design_faces")):
        src = face["lineage"].get("source", face["lineage"])
        if "sketch_entity_id" not in src:
            caps.add(src["role"])
            continue
        k = (src["operation_id"], src["sketch_entity_id"], src["role"])
        span = face.get("metadata", face).get("source_domain")
        key = k, span["source_span_index"] if span else None
        assert key in expected
        parent = parents[
            face["region"]["parent"] if "region" in face else face["block"]
        ]
        a, b = restriction(sources[k], span, wall(parent, face, height))
        count["nurbs" if span else "line"] += 1
        used[key].append(sorted((a, b)))
    assert caps == {"cap_start", "cap_end"} and used.keys() == expected.keys()
    for key, (a, b) in expected.items():
        cursor = a
        for x, y in sorted(used[key]):
            assert cursor == x and x < y, (key, cursor, x, y)
            cursor = y
        assert cursor == b
    return count
