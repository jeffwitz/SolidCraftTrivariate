"""Boundary incidence by common extraction traces, not by point proximity."""

from collections import defaultdict, Counter
import csv
from kernel import trace
from fan import evaluate, audit


def key(rows):
    sequence = tuple(tuple(sorted(row.items())) for row in rows)
    return min(sequence, sequence[::-1])


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def triple(a, b, c):
    return sum(a[i] * (b[i - 2] * c[i - 1] - b[i - 1] * c[i - 2]) for i in range(3))


def mid(points):
    weights = {3: (1, 2, 1), 4: (1, 3, 3, 1)}[len(points)]
    return audit.pt([sum(t * x for t, x in zip(weights, row)) for row in zip(*points)])


def edges(rows):
    for s in (1, 4):
        for high in (0, 1):
            at = [j for j in range(16) if j // s % 4 == 3 * high]
            yield at, [rows[i] for i in at]


def side_edges(rows, point, d, high):
    # Positive chart orientation (sweep, height, depth). The prism side
    # parameters are oriented by the same axis conventions as the boxes.
    for indices, boundary in edges(rows):
        side = 1 if indices[1] - indices[0] == 4 else 4
        upper = indices[0] // side % 4 == 3
        sign = (-1) ** (d + (not high) + (side == 1) + (not upper))
        tangent = boundary if sign == 1 else boundary[::-1]
        v = [point(r) for r in tangent]
        along = sub(mid(v[1:]), mid(v[:-1]))
        pos = mid(v)
        rays = []
        for step in (1, 2, 3):
            inner = [
                point(rows[i + step * side * (-1 if upper else 1)]) for i in indices
            ]
            rays.append(sub(mid(inner), pos))
        ray = next(
            r
            for r in rays
            if any(r[i - 1] * along[i - 2] != r[i - 2] * along[i - 1] for i in range(3))
        )
        yield key(boundary), along, ray


def shell(pts, cells, orders, right):
    # Archive-specific stock: lower and upper flats, four lateral planes
    # and optionally their rounded UPPER perimeter. Cut sides below the
    # belt may meet that rim. Triangular depth ends are flat pocket walls.
    side = {(i, d, 1) for i, j, d in orders} | {(j, d, 0) for i, j, d in orders}
    limits = [(min(q), max(q)) for q in zip(*(audit.pt(p) for p in pts.values()))]
    cache = {}

    def point(row):
        if id(row) not in cache:
            cache[id(row)] = evaluate(row, pts)
        return cache[id(row)]

    exterior = defaultdict(list)
    for i, rs in cells.items():
        for d in range(3):
            for hi in (0, 1):
                if (i, d, hi) in side:
                    continue
                if len(rs) == 40:
                    if d == 0 and hi == (i in right):
                        continue
                    if d == 2:
                        # Vertices A, B, C of the triangular cap; incoming
                        # tangent orientation is reversed on an upper cap.
                        for line, inner in [
                            ([0, 1, 3, 6], [2, 4, 7]),
                            ([6, 7, 8, 9], [3, 4, 5]),
                            ([9, 5, 2, 0], [8, 4, 1]),
                        ]:
                            edge = [rs[4 * k + 3 * hi] for k in line]
                            v = [point(r) for r in edge]
                            a = sub(mid(v[1:]), mid(v[:-1]))
                            if not hi:
                                a = tuple(-x for x in a)
                            ray = sub(
                                mid([point(rs[4 * k + 3 * hi]) for k in inner]), mid(v)
                            )
                            stock = all(audit.pt(p)[1] in limits[1] for p in v)
                            exterior[key(edge)].append((not stock, a, ray))
                        continue
                face = trace(rs, d, hi, i in right)[0]
                xyz = list(zip(*(audit.pt(point(r)) for r in face)))
                stock = any(
                    min(v) == max(v) and v[0] in limit for v, limit in zip(xyz, limits)
                )
                # Upper perimeter blends vary in z, touch the upper plane
                # and a stock side along the whole lower boundary.
                rim = (
                    d == 2
                    and max(xyz[2]) == limits[2][1]
                    and any(
                        all(xyz[a][k] in limits[a] for k in (0, 4, 8, 12))
                        for a in (0, 1)
                    )
                )
                for edge, along, ray in side_edges(face, point, d, hi):
                    exterior[edge].append((not (stock or rim), along, ray))
    result = {}
    for edge, sides in exterior.items():
        assert len(sides) == 2, len(sides)
        (cut, u, v), (other, t, w) = sides
        assert all(x == -y for x, y in zip(u, t)), (u, t)
        # outward = tangent cross inward ray. Positive signed offset of
        # the other boundary ray means a reentrant material edge.
        result[edge] = cut or other, triple(u, v, w) > 0
    return result


def inventory(path, pts, cells, orders, right, keys, ranks):
    exposed = shell(pts, cells, orders, right)
    print("boundary edge flags (wall,reentrant)", Counter(exposed.values()))
    counts = Counter()
    with path.open("w") as stream:
        out = csv.writer(stream)
        out.writerow(
            (
                "left",
                "right",
                "axis",
                "original",
                "chart_order",
                "wall_edge",
                "reentrant_mid",
                "exterior_edge",
                "trace_rank_if_c0",
            )
        )
        for (i, j, d), o in orders.items():
            face = trace(cells[i], d, True, i in right)[0]
            flags = [exposed[key(r)] for _, r in edges(face) if key(r) in exposed]
            wall = any(f[0] for f in flags)
            concave = any(f[1] for f in flags)
            if not o:
                counts[wall, concave, bool(flags)] += 1
            out.writerow(
                (
                    i,
                    j,
                    d,
                    keys.get((i, j, d), ""),
                    o,
                    int(wall),
                    int(concave),
                    int(bool(flags)),
                    ranks.get((i, j, d), ""),
                )
            )
    print("C0 by wall, reentrant midpoint, exterior edge", counts)
