"""Measurement of option A: a conforming tensor layout without T junctions.

Cuts (four axis rays per hole or pocket contour, one ray per reentrant
outline corner) stop only on contours: a cut crossing another cut makes an
X node, never a T. In each z layer, every material face must have one
neighbour per patch side, so the points where the neighbour changes along
its boundary are mandatory patch corners. Opposite patch sides and shared
interface sides form chords; every chord carries one knot vector. The
number of knots of a chord is bounded below by its most loaded side and
above by the sum of the C0 breaks (contour vertices, NURBS span joints) of
all its sides. Controls per parent: 2 (p n_u + 1)(p n_v + 1), p = 2.

Diagnostic only (floating geometry): it counts, it does not certify.
"""
import json, math, sys, glob, os
import numpy as np
from shapely.geometry import Polygon, LineString, Point
from shapely.ops import unary_union, polygonize

sys.path.insert(0, os.path.dirname(__file__))
from few_patches import contour, segment, nurbs_points  # noqa: E402

DEGREE = 2
TOL = 1e-6


def nurbs_joints(entity):
    """Points of a NURBS entity at its distinct interior knots (C0 breaks of
    its Bézier extraction)."""
    p = entity["degree"]
    knots = [float(k) for k in entity["knots"]]
    inner = sorted(set(knots[p + 1:-p - 1]))
    C = np.array(entity["controls"], dtype=float)
    def point(t):
        # de Boor in floats
        n = len(C)
        span = max(i for i in range(p, n) if knots[i] <= t)
        d = [C[span - p + j].copy() for j in range(p + 1)]
        for r in range(1, p + 1):
            for j in range(p, r - 1, -1):
                i = span - p + j
                a = (t - knots[i]) / (knots[i + p + 1 - r] - knots[i])
                d[j] = (1 - a) * d[j - 1] + a * d[j]
        return (d[p][0] / d[p][2], d[p][1] / d[p][2])
    return [point(t) for t in inner]


def breaks(recipe):
    """All C0 break points of the contours: polygon vertices, NURBS joints."""
    out = [tuple(map(float, v)) for v in recipe["outer"].get("vertices", [])]
    for op in recipe["operations"]:
        if "vertices" in op:
            out += [tuple(map(float, v)) for v in op["vertices"]]
        for e in op.get("nurbs_entities", []):
            out += nurbs_joints(e)
            c = e["controls"]
            out += [(c[0][0] / c[0][2], c[0][1] / c[0][2])]
    return out


def first_contour_hit(p, d, contours_boundary, length=1e4):
    ray = LineString([p, (p[0] + d[0] * length, p[1] + d[1] * length)])
    hit = ray.intersection(contours_boundary)
    best = None
    for g in getattr(hit, "geoms", [hit]):
        for q in (g.coords if not g.is_empty else []):
            dist = math.dist(p, q)
            if dist > 1e-7 and (best is None or dist < best[0]):
                best = (dist, q)
    return best[1] if best else None


def conforming_cuts(outer, holes):
    boundary = unary_union([LineString(c + [c[0]]) for c in [outer] + holes])
    cuts = []
    n = len(outer)
    area = sum(outer[i][0] * outer[(i + 1) % n][1] - outer[(i + 1) % n][0] * outer[i][1] for i in range(n))
    for i in range(n):
        a, o, b = outer[i - 1], outer[i], outer[(i + 1) % n]
        cross = (o[0] - a[0]) * (b[1] - o[1]) - (o[1] - a[1]) * (b[0] - o[0])
        if cross * area < 0:
            d = (o[0] - a[0], o[1] - a[1]); l = math.hypot(*d)
            end = first_contour_hit(o, (d[0] / l, d[1] / l), boundary)
            if end:
                cuts.append(segment(o, end))
    for h in holes:
        for d in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
            along = [x * d[0] + y * d[1] for x, y in h]
            far = max(along)
            ties = [p for p, a in zip(h, along) if abs(a - far) < 1e-9]
            ties.sort(key=lambda p: -(p[1] * d[0] - p[0] * d[1]))
            end = first_contour_hit(ties[0], d, boundary)
            if end:
                cuts.append(segment(ties[0], end))
    return cuts


def label_ring(face, faces, material_index):
    """Neighbour label of every boundary segment of a face ring."""
    ring = list(face.exterior.coords)
    labels = []
    for a, b in zip(ring, ring[1:]):
        mid = Point((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        neighbour = "B"
        for k in material_index:
            g = faces[k]
            if g is not face and g.exterior.distance(mid) < TOL:
                neighbour = k
                break
        labels.append(neighbour)
    return ring, labels


def turning(a, b, c):
    u = (b[0] - a[0], b[1] - a[1]); v = (c[0] - b[0], c[1] - b[1])
    return math.atan2(u[0] * v[1] - u[1] * v[0], u[0] * v[0] + u[1] * v[1])


def measure(recipe):
    outer = [tuple(map(float, v)) for v in recipe["outer"]["vertices"]]
    h = recipe["height_mm"]
    ops = recipe["operations"]
    contours = [contour(o) for o in ops]
    cuts = conforming_cuts(outer, contours)
    lines = [LineString(outer + [outer[0]])] + [LineString(c + [c[0]]) for c in contours] + cuts
    regions = [r for r in polygonize(unary_union(lines)) if r.area > 1e-9]
    levels = sorted({0.0, float(h)} | {float(z) for o in ops for z in o["z_interval_mm"]})
    layers = list(zip(levels, levels[1:]))
    breakpoints = breaks(recipe)
    outer_poly = Polygon(outer)
    report = {"patches": 0, "extra_splits": 0, "nonsimple": 0, "controls_low": 0, "controls_high": 0}
    for (z0, z1) in layers:
        removed = [Polygon(c) for c, o in zip(contours, ops)
                   if o["z_interval_mm"][0] <= z0 and z1 <= o["z_interval_mm"][1]]
        material = [k for k, r in enumerate(regions)
                    if outer_poly.contains(r.representative_point())
                    and not any(m.contains(r.representative_point()) for m in removed)]
        sides_of = {}
        side_breaks = {}
        parent = {}
        def find(x):
            while parent.setdefault(x, x) != x:
                x = parent[x]
            return x
        def union(a, b):
            parent[find(a)] = find(b)
        for k in material:
            face = regions[k]
            if len(face.interiors):
                report["nonsimple"] += 1
                continue
            ring, labels = label_ring(face, regions, material)
            m = len(labels)
            changes = [i for i in range(m) if labels[i] != labels[i - 1]]
            corners = list(changes)
            if len(corners) > 4:
                report["extra_splits"] += math.ceil((len(corners) - 4) / 2)
                corners = corners[:4]
            if len(corners) < 4:
                pts = ring[:-1]
                turns = sorted(((turning(pts[i - 1], pts[i], pts[(i + 1) % m]), i) for i in range(m)), reverse=True)
                for _, i in turns:
                    if len(corners) == 4:
                        break
                    if i not in corners:
                        corners.append(i)
            corners.sort()
            sides = []
            for s in range(4):
                a, b = corners[s], corners[(s + 1) % 4]
                idx = list(range(a, b)) if b > a else list(range(a, m)) + list(range(0, b))
                pts = [ring[i] for i in idx[1:]]
                nb = {labels[i] for i in idx}
                n_breaks = sum(1 for q in breakpoints
                               if any(math.dist(q, r) < TOL for r in pts))
                sides.append((nb, n_breaks))
                side_breaks[(k, s)] = n_breaks
            sides_of[k] = sides
            union((k, 0), (k, 2))
            union((k, 1), (k, 3))
            report["patches"] += 1
        # interface sides: a side of k whose single neighbour is j pairs with
        # the side of j whose single neighbour is k
        for k, sides in sides_of.items():
            for s, (nb, _) in enumerate(sides):
                if len(nb) == 1 and next(iter(nb)) != "B":
                    j = next(iter(nb))
                    for t, (nb2, _) in enumerate(sides_of.get(j, [])):
                        if nb2 == {k}:
                            union((k, s), (j, t))
        chords = {}
        for key, n in side_breaks.items():
            chords.setdefault(find(key), []).append(n)
        low = {c: max(v) for c, v in chords.items()}
        high = {c: sum(v) for c, v in chords.items()}
        for k in sides_of:
            for bound, name in ((low, "controls_low"), (high, "controls_high")):
                nu = bound[find((k, 0))] + 1
                nv = bound[find((k, 1))] + 1
                report[name] += 2 * (DEGREE * nu + 1) * (DEGREE * nv + 1)
    return report


if __name__ == "__main__":
    corpus, current = sys.argv[1], sys.argv[2]
    rows = json.load(open(current)) if os.path.exists(current) else {}
    print("| body | current parents | current controls | A patches | A extra splits | A non-simple | A controls (low-high) |")
    print("|---|---|---|---|---|---|---|")
    for f in sorted(glob.glob(os.path.join(corpus, "gen*.recipe.json"))):
        name = os.path.basename(f)[:5]
        r = measure(json.load(open(f)))
        cur = rows.get(name, {})
        print(f"| {name} | {cur.get('parents', '?')} | {cur.get('controls', '?')} | {r['patches']} | "
              f"{r['extra_splits']} | {r['nonsimple']} | {r['controls_low']}-{r['controls_high']} |")
