"""Independent lateral boundary oracle for the tangent web regression.

In a section a valid web between two separate disks contributes two
straight lines and two clockwise arcs. The latter cancel the covered
parts of the complete disk boundaries. Compare oriented intervals on
each support and each height interval in exact rational arithmetic.
The fixture has disjoint eyes, interior bores and non-overlapping web
interiors outside the eyes. This check is independent of STEP Booleans.
"""

from collections import Counter
from fractions import Fraction as F
from math import comb, isqrt


def difference(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def xy(p):
    return (p[0] / p[3], p[1] / p[3])


def polar(p):
    # Continuous in each open quadrant and strictly increasing modulo four.
    x, y = p
    if y >= 0:
        return 1 - x / (abs(x) + y)
    return 3 + x / (abs(x) - y)


def section_rows(face, U, n, k, a, b):
    # Polar form on one span. Evaluate the de Boor triangle at each
    # multiset of endpoints. No assumption about interior multiplicities.
    assert U[k] <= a < b <= U[k + 1]
    if a == U[k] and b == U[k + 1] and U.count(a) >= n and U.count(b) >= n:
        return face[k - n : k + 1]
    result = []
    for j in range(n + 1):
        poles = face[k - n : k + 1]
        for r, u in enumerate([a] * (n - j) + [b] * j, 1):
            for i in range(n, r - 1, -1):
                left, right = U[k - n + i], U[k + 1 + i - r]
                w = (u - left) / (right - left)
                assert 0 <= w <= 1
                poles[i] = [
                    tuple((1 - w) * x + w * y for x, y in zip(p, q, strict=True))
                    for p, q in zip(poles[i - 1], poles[i], strict=True)
                ]
        result.append(poles[n])
    return result


def lateral(p, cut):
    axis, side = cut["axis"], cut["upper"]
    assert axis in (0, 1) and p["degrees"][2] == 1
    along = 1 - axis
    n = p["degrees"][along]
    shape = p["shape"]
    f = (shape[axis] - 1) if side else 0
    face = []
    for i in range(shape[along]):
        j = i * shape[1] + f if axis else f * shape[1] + i
        start = j * shape[2]
        face.append([tuple(map(F, h)) for h in p["controls"][start : start + shape[2]]])
    (a, b), (c, d) = [[F(*q) for q in t] for t in cut["domain"]]
    U, W = ([F(*q) for q in p["knots"][k]] for k in (along, 2))
    assert 0 <= a < b <= 1 and 0 <= c < d <= 1
    assert len(U) == len(face) + n + 1 and U[n] == 0 and U[len(face)] == 1
    for k in range(n, len(face)):
        left, right = max(a, U[k]), min(b, U[k + 1])
        if left >= right:
            continue
        rows = section_rows(face, U, n, k, left, right)
        if side == bool(axis):
            rows.reverse()
        for w in range(1, shape[2]):
            u, v = max(c, W[w]), min(d, W[w + 1])
            if u >= v:
                continue
            lo, hi = [rows[0][j][2] / rows[0][j][3] for j in (w - 1, w)]
            assert lo < hi
            # The entire surface is a product on this span.
            for row in rows:
                t, s = row[w - 1 : w + 1]
                assert t[3] > 0 and t[:2] == s[:2] and t[3] == s[3]
                assert t[2] == t[3] * lo and s[2] == s[3] * hi
            slope = (hi - lo) / (W[w + 1] - W[w])
            yield [r[w] for r in rows], tuple(lo + (r - W[w]) * slope for r in (u, v))


def on_circle(path, center, r2):
    # All coefficients of X^2 + Y^2 - R^2 W^2 must vanish.
    n = len(path) - 1
    translated = [(x - w * center[0], y - w * center[1], w) for x, y, _, w in path]
    error = Counter()
    for i, a in enumerate(translated):
        for j, b in enumerate(translated):
            error[i + j] += (
                comb(n, i) * comb(n, j) * (dot(a[:2], b[:2]) - r2 * a[2] * b[2])
            )
    assert not any(error.values())
    u, v = translated[0][:2], translated[-1][:2]
    # The control polygon stays in an open semicircle and advances
    # strictly in the chord direction. No extra turns are possible.
    pole = tuple(x + y for x, y in zip(u, v))
    assert all(dot(pole, a[:2]) > 0 for a in translated)
    advance = [dot(difference(v, u), a[:2]) / a[2] for a in translated]
    assert all(a < b for a, b in zip(advance, advance[1:]))
    if u[0] * v[1] > u[1] * v[0]:
        return polar(u), polar(v), 1
    return polar(v), polar(u), -1


def rounded_corner(path, a, b, nominal):
    """Recover a circle from its own end tangent and chord.

    Verify the complete span on the recovered circle and bound the
    distance from every nominal radius on all of its rays. Each bound
    uses integer square root intervals and all Bernstein coefficients.
    """
    x, y = difference(xy(path[1]), xy(path[0]))
    normal = (-y, x)
    chord = difference(xy(path[-1]), xy(path[0]))
    t = dot(chord, chord) / (2 * dot(chord, normal))
    center = tuple(p + t * q for p, q in zip(xy(path[0]), normal))
    radius2 = dot(normal, normal) * t**2
    measured = on_circle(path, center, radius2)
    assert measured[2] == -1
    u, v = difference(a, center), difference(b, center)
    assert dot(u, u) == dot(v, v) == radius2 and u[0] * v[1] > u[1] * v[0]
    scale = 10**30
    radii = [dot(p, p) for p in (difference(a, nominal), difference(b, nominal))]
    low, high = [F(isqrt(r * scale**2 // 1), scale) for r in sorted(radii)]
    allowance = low / 10**6
    lower = (high + F(1, scale) - allowance) ** 2
    upper = (low + allowance) ** 2
    n = len(path) - 1
    terms, weights = Counter(), Counter()
    data = [(x - w * nominal[0], y - w * nominal[1], w) for x, y, _, w in path]
    for i, p in enumerate(data):
        for j, q in enumerate(data):
            factor = comb(n, i) * comb(n, j)
            terms[i + j] += factor * dot(p[:2], q[:2])
            weights[i + j] += factor * p[2] * q[2]
    for k in range(2 * n + 1):
        assert lower <= terms[k] / weights[k] <= upper
    return (center, polar(u), polar(v)), measured


class WallCoverage(Counter):
    def add(self, identity, z, a, b, sign):
        for height, direction in zip(z, (sign, -sign)):
            self[identity, height, a] += direction
            self[identity, height, b] -= direction
            if a > b:
                self[identity, height, 0] += direction
                self[identity, height, 4] -= direction


def compare_walls(features, changes, body):
    # The signed changes of multiplicity in (height, support coordinate)
    # identify the entire oriented lateral boundary in each open slab.
    delta = WallCoverage()
    arc = delta.add
    supports, lines, corners = {}, {}, {}
    points = {}
    for move in changes:
        x, y, X, Y = (F(move[t]) for t in ("x", "y", "X", "Y"))
        for e in ("previous", "next"):
            points[move[e], (x, y)] = X, Y
    for f in features:
        if f["type"] != "cylinder":
            continue
        label = f"feature-{f['id']}"
        center = tuple(F(str(v)) for v in f["base"][:2])
        supports[label] = center, F(f["radius"]) ** 2
        z = F(str(f["base"][2]))
        arc(label, (z, z + F(f["height"])), 0, 4, 1 if f["operation"] == "cut" else -1)

    def owner(p):
        (match,) = [
            (i, difference(p, c))
            for i, (c, r2) in supports.items()
            if dot(difference(p, c), difference(p, c)) == r2
        ]
        return match

    sketches = {f["id"]: f for f in features if f["type"] == "sketch"}
    layers = [
        source["plane"].get("distance", "0")
        for f in features
        if f["type"] == "extrude" and f["operation"] == "join"
        for source in [sketches[f["sketch"]]]
    ]
    for f in features:
        if f["type"] != "extrude":
            continue
        source = sketches[f["sketch"]]
        sk = source["sketch"]
        start = F(source["plane"].get("distance", "0"))
        z = start, start + F(f["extent"]["distance"])
        hole = f["operation"] == "cut"
        if hole:
            # The window is wholly within the single connecting web.
            (base,) = layers
            (web,) = [
                t
                for t in features
                if t["type"] == "extrude" and t["operation"] == "join"
            ]
            span = F(base), F(base) + F(web["extent"]["distance"])
            assert z[0] <= span[0] < span[1] <= z[1]
            z = span
        links = {}
        for edge in sk["curves"]:
            if edge.get("construction", False):
                continue
            key = f"feature-{f['id']}/sketch-{source['id']}/{edge['id']}"
            a, b = [
                tuple(F(str(v)) for v in sk["points"][edge[k]]["pos"])
                for k in ("a", "b")
            ]
            a, b = points.get((key, a), a), points.get((key, b), b)
            if hole:
                if edge["type"] == "line":
                    lines[key] = (b, a)
                    arc(key, z, 0, 1, -1)
                else:
                    origin = tuple(F(str(v)) for v in sk["points"][edge["c"]]["pos"])
                    corners[key] = a, b, origin, z, True
                continue
            (left, u), (right, v) = [owner(a), owner(b)]
            if left != right:
                lines[key] = (a, b)
                assert dot(u, difference(b, a)) >= 0 and dot(v, difference(a, b)) >= 0
                arc(key, z, 0, 1, -1)
                links.setdefault(left, {})["out"] = polar(u)
                links.setdefault(right, {})["in"] = polar(v)
        if hole:
            continue
        assert len(links) == 2
        for label, ends in links.items():
            arc(label, z, ends["out"], ends["in"], 1)
    verify_walls(body, supports, lines, corners, delta)


def verify_walls(body, supports, lines, corners, delta):
    arc = delta.add
    observed = {}
    by_name = {p["id"]: p for p in body["parents"]}
    for slab in body["boundary_regions"]:
        cut = slab["region"]
        if cut["axis"] == 2:
            continue
        label = slab["lineage"]["operation_id"]
        key = slab["lineage"]["sketch_entity_id"]
        for contour, z in lateral(by_name[cut["parent"]], cut):
            if key in corners:
                a, b, origin, expected, hole = corners[key]
                direction = 1 if hole else -1
                support, interval = rounded_corner(contour[::direction], a, b, origin)
                if key not in observed:
                    observed[key] = support
                    arc(key, expected, *support[1:], direction)
                assert support == observed[key]
                arc(key, z, *interval[:2], direction * interval[2])
            elif label in supports:
                arc(label, z, *on_circle(contour, *supports[label]))
            else:
                a, b = lines[key]
                v = difference(b, a)
                parameters = []
                for row in contour:
                    t = difference(xy(row), a)
                    assert t[0] * v[1] == t[1] * v[0]
                    parameters.append(dot(t, v) / dot(v, v))
                assert all(x < y for x, y in zip(parameters, parameters[1:]))
                arc(key, z, parameters[0], parameters[-1], 1)
    assert corners.keys() == observed.keys()
    assert not any(delta.values()), [(k, v) for k, v in delta.items() if v][:3]
