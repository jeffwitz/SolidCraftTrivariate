"""Exact local sketch coordinates. Clockwise wall, radial coordinate, depth."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "turning_sweep"))
from determinant import zeros, restriction
from fan import mix, require


@dataclass(frozen=True)
class Span:
    source: str
    lo: F
    hi: F
    points: tuple


@dataclass(frozen=True)
class Section:
    spans: tuple
    strips: tuple  # five radial spline poles at each of four tangential handles
    box: tuple


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def norm(a):
    return max(map(abs, a))


def average(*points):
    return tuple(sum(axis, F()) / len(points) for axis in zip(*points, strict=True))


def split(span, level):
    if not level:
        yield span
        return
    mid = (span.lo + span.hi) / 2
    for right, (a, b) in enumerate(((span.lo, mid), (mid, span.hi))):
        part = restriction(span.points, F(1, 2), right)
        yield from split(Span(span.source, a, b, tuple(part)), level - 1)


def sketch(entities):
    spans = []
    for e in entities:
        c = e["controls"]
        require(
            e["degree"] == 3 and e["knots"] == [0] * 4 + [1] * 4 and len(c) == 4,
            "not one cubic",
        )
        require(
            all(
                len(p) == 3 and p[2] == c[0][2] > 0 and all(type(x) is int for x in p)
                for p in c
            ),
            "not polynomial",
        )
        points = tuple((F(x, w), F(y, w)) for x, y, w in c)
        spans.append(Span(e["id"], F(0), F(1), points))
    require(
        spans and len({s.source for s in spans}) == len(spans),
        "missing or repeated source",
    )
    require(
        all(spans[i - 1].points[-1] == s.points[0] for i, s in enumerate(spans)),
        "open chain",
    )
    return tuple(spans)


def star(spans, centre):
    # Strict clockwise angle throughout each cubic, variation < pi. Count
    # crossings of the positive horizontal ray on the chord polygon.
    turns = 0
    for span in spans:
        p = [subtract(q, centre) for q in span.points]
        for a, b in zip(p, p[1:]):
            u, v = subtract(b, a)
            require(all(y * u > x * v for x, y in p), "unproved radial graph")
        turns += int(p[0][1] > 0 >= p[-1][1])
    require(turns == 1, "wrong winding")


def rectangle(spans, centre, box):
    # Project nodes radially. Snap one neighbouring node to each corner,
    # then require one clockwise cycle of strictly positive straight edges.
    xy = []
    for s in spans:
        ray = subtract(s.points[0], centre)
        scale = min((box[d][r > 0] - centre[d]) / r for d, r in enumerate(ray) if r)
        xy.append(mix(centre, s.points[0], scale))
    used = set()
    for corner in product(*box):
        i = min(range(len(xy)), key=lambda i: norm(subtract(xy[i], corner)))
        require(i not in used, "unresolved box corner")
        xy[i] = corner
        used.add(i)
    for i, b in enumerate(xy):
        a = xy[i - 1]
        require(
            any(
                a[j] == b[j] == box[j][high]
                and (b[1 - j] > a[1 - j]) == (j == high)
                and a != b
                for j, high in product(range(2), repeat=2)
            ),
            "bad perimeter",
        )
    return xy


def edge(perimeter, i):
    n = len(perimeter)
    a, b = perimeter[i], perimeter[(i + 1) % n]

    def handle(x, y, other):
        length = norm(subtract(x, y))
        # Same-side shared endpoint speed; at corners use this side only.
        share = any(u == v == w for u, v, w in zip(x, y, other))
        speed = min(length, norm(subtract(x, other))) if share else length
        return mix(x, y, speed / (3 * length))

    return a, handle(a, b, perimeter[i - 1]), handle(b, a, perimeter[(i + 2) % n]), b


def directions(spans):
    # Rotated wall tangents, bounded by the local-frame infinity norm.
    # These are design directions, not an offset approximation.
    def normal(a, b):
        u, v = subtract(b, a)
        h = norm((u, v))
        require(h, "stationary tangent")
        return -v / h, u / h

    poles = [
        average(normal(*spans[i - 1].points[-2:]), normal(*s.points[:2]))
        for i, s in enumerate(spans)
    ]
    for i in range(len(spans)):
        a, b, c, d = (poles[j % len(poles)] for j in range(i - 1, i + 3))
        # Periodic uniform cubic on the working intervals.
        yield (
            average(a, b, b, b, b, c),
            average(b, b, c),
            average(b, c, c),
            average(b, c, c, c, c, d),
        )


def build(entities, box, level=3, ratio=F(1, 8)):
    require(
        type(level) is int and 0 <= level <= 7 and isinstance(ratio, F) and ratio > 0,
        "bad design parameters",
    )
    require(
        len(box) == 2
        and all(len(r) == 2 and all(type(x) in (int, F) for x in r) for r in box),
        "bad box",
    )
    box = tuple(tuple(map(F, r)) for r in box)
    spans = tuple(p for s in sketch(entities) for p in split(s, level))
    centre = average(*(s.points[0] for s in spans))
    gap = min(
        min(x - a, b - x) for s in spans for p in s.points for x, (a, b) in zip(p, box)
    )
    require(gap > 0, "box clearance")
    star(spans, centre)
    perimeter = rectangle(spans, centre, box)
    strips = []
    for i, (s, vs) in enumerate(zip(spans, directions(spans))):
        rows = []
        for p, v, outer in zip(s.points, vs, edge(perimeter, i)):
            q = tuple(x + gap * ratio * w for x, w in zip(p, v))
            rows.append((p, mix(p, q, F(1, 3)), q, mix(p, q, F(5, 3)), outer))
        strips.append(tuple(rows))
    result = Section(spans, tuple(strips), box)
    for i in range(len(spans)):
        require(strips[i - 1][-1] == strips[i][0], "broken periodic trace")
        for layer in (0, 1):
            require(not zeros(net(result, i, layer, (0, 1))), "singular cell")
    return result


def radial(row, layer):
    a, b, c, d, e = row
    mid = average(b, c, c, d)
    return ((a, b, average(b, c), mid), (mid, average(c, d), d, e))[layer]


def net(section, i, layer, depth):
    require(
        depth[0] < depth[1] and all(type(x) in (int, F) for x in depth), "bad depth"
    )
    return tuple(
        (x, y, z, 1)
        for row in section.strips[i]
        for x, y in radial(row, layer)
        for z in (depth[0] + F(k, 3) * (depth[1] - depth[0]) for k in range(4))
    )
