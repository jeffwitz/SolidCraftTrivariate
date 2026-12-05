"""Diagnostic: how many tensor patches a section needs without triangulation.

For each corpus recipe and each z layer, cut the material section with
straight cuts (2 or 4 per hole, one per reentrant outline corner), take the
regions of the arrangement and map each region from a square with a Coons
patch whose four sides follow the region boundary (curves kept as curves,
intermediate corners as C0 points). The Jacobian sign is sampled on a dense
grid: diagnostic only, the kernel must certify exactly.
"""
import json, math, sys, glob, os
import numpy as np
from shapely.geometry import Polygon, LineString, Point
from shapely.ops import unary_union, polygonize

SAMPLES = 96      # points per NURBS hole
GRID = 64         # Jacobian sampling grid per patch
ANGLES = [0, 90, 45, 135, 30, 60, 120, 150]


def nurbs_points(entity, n=SAMPLES):
    p = entity["degree"]
    U = [float(k) for k in entity["knots"]]
    C = np.array(entity["controls"], dtype=float)  # x w, y w, w
    def basis(i, k, t):
        if k == 0:
            last = t == U[-1] and U[i] < U[i + 1] == U[-1]
            return 1.0 if (U[i] <= t < U[i + 1]) or last else 0.0
        a = 0.0 if U[i + k] == U[i] else (t - U[i]) / (U[i + k] - U[i]) * basis(i, k - 1, t)
        b = 0.0 if U[i + k + 1] == U[i + 1] else (U[i + k + 1] - t) / (U[i + k + 1] - U[i + 1]) * basis(i + 1, k - 1, t)
        return a + b
    pts = []
    for t in np.linspace(U[p], U[-p - 1], n, endpoint=False):
        h = sum(basis(i, p, t) * C[i] for i in range(len(C)))
        pts.append((h[0] / h[2], h[1] / h[2]))
    return pts


def contour(op):
    if "vertices" in op:
        return [tuple(map(float, v)) for v in op["vertices"]]
    pts = []
    for e in op["nurbs_entities"]:
        pts += nurbs_points(e)
    return pts


EPS = 1e-6


def segment(a, b):
    """Segment a-b prolonged by EPS at both ends, so that the arrangement
    nodes it on the curves it ends on."""
    d = (b[0] - a[0], b[1] - a[1]); l = math.hypot(*d)
    d = (d[0] / l * EPS, d[1] / l * EPS)
    return LineString([(a[0] - d[0], a[1] - d[1]), (b[0] + d[0], b[1] + d[1])])


def ray_hit(p, d, boundary, length=1e4):
    ray = LineString([p, (p[0] + d[0] * length, p[1] + d[1] * length)])
    hit = ray.intersection(boundary)
    best = None
    for g in getattr(hit, "geoms", [hit]):
        for q in (g.coords if not g.is_empty else []):
            dist = math.dist(p, q)
            if dist > 1e-7 and (best is None or dist < best[0]):
                best = (dist, q)
    return best[1] if best else None


def hole_cuts(hole, others_boundary, material, angle):
    poly = Polygon(hole)
    c = poly.centroid
    d = (math.cos(math.radians(angle)), math.sin(math.radians(angle)))
    line = LineString([(c.x - d[0] * 1e4, c.y - d[1] * 1e4), (c.x + d[0] * 1e4, c.y + d[1] * 1e4)])
    inter = line.intersection(poly.exterior)
    pts = [q for g in getattr(inter, "geoms", [inter]) for q in g.coords]
    if len(pts) < 2:
        return None
    ts = [(q[0] - c.x) * d[0] + (q[1] - c.y) * d[1] for q in pts]
    lo, hi = pts[int(np.argmin(ts))], pts[int(np.argmax(ts))]
    cuts = []
    for start, sign in ((hi, 1), (lo, -1)):
        end = ray_hit(start, (sign * d[0], sign * d[1]), others_boundary)
        if end is None:
            return None
        if not material.buffer(1e-5).contains(LineString([start, end])):
            return None
        cuts.append(segment(start, end))
    return cuts


def reflex_cuts(outer, boundary, material):
    n = len(outer)
    area = sum(outer[i][0] * outer[(i + 1) % n][1] - outer[(i + 1) % n][0] * outer[i][1] for i in range(n))
    cuts = []
    for i in range(n):
        p, o, q = outer[i - 1], outer[i], outer[(i + 1) % n]
        cross = (o[0] - p[0]) * (q[1] - o[1]) - (o[1] - p[1]) * (q[0] - o[0])
        if cross * area >= 0:
            continue  # convex
        options = []
        for a, b in ((p, o), (q, o)):  # continue incoming edge, or outgoing edge backwards
            d = (o[0] - a[0], o[1] - a[1]); l = math.hypot(*d); d = (d[0] / l, d[1] / l)
            end = ray_hit(o, d, boundary)
            if end is not None and material.buffer(1e-5).contains(LineString([o, end])):
                options.append(segment(o, end))
        if options:
            cuts.append(min(options, key=lambda s: s.length))
    return cuts


def corners(ring):
    pts = ring[:-1]
    n = len(pts)
    turn = []
    for i in range(n):
        a, b, c = pts[i - 1], pts[i], pts[(i + 1) % n]
        u = (b[0] - a[0], b[1] - a[1]); v = (c[0] - b[0], c[1] - b[1])
        ang = math.atan2(u[0] * v[1] - u[1] * v[0], u[0] * v[0] + u[1] * v[1])
        turn.append(ang)
    return pts, turn


def coons_valid(region):
    if len(region.interiors):
        return False, "not simply connected"
    ring = list(region.exterior.orient(1.0).coords) if hasattr(region.exterior, "orient") else list(Polygon(region.exterior).exterior.coords)
    poly = Polygon(ring)
    if poly.exterior.is_ccw is False:
        ring = ring[::-1]
    pts, turn = corners(ring)
    n = len(pts)
    # four patch corners: the four largest left turns
    order = sorted(range(n), key=lambda i: -turn[i])[:4]
    if len(order) < 4 or turn[order[3]] <= 0:
        # not enough convex corners: split the longest arcs by arc length
        order = [i for i in order if turn[i] > 0]
        cum = np.cumsum([0] + [math.dist(pts[i], pts[(i + 1) % n]) for i in range(n)])
        while len(order) < 4:
            s = sorted(order)
            gaps = [((s[(k + 1) % len(s)] - s[k]) % n or n, s[k]) for k in range(len(s))] if s else [(n, 0)]
            g, start = max(gaps)
            order.append((start + g // 2) % n)
    cs = sorted(order)
    sides = []
    for k in range(4):
        a, b = cs[k], cs[(k + 1) % 4]
        idx = list(range(a, b + 1)) if b > a else list(range(a, n)) + list(range(0, b + 1))
        sides.append(np.array([pts[i % n] for i in idx]))
    def param(side):
        s = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(side, axis=0), axis=1))])
        s /= s[-1]
        return lambda t: np.array([np.interp(t, s, side[:, 0]), np.interp(t, s, side[:, 1])]).T
    B, R, T, L = param(sides[0]), param(sides[1]), param(sides[2][::-1]), param(sides[3][::-1])
    u = np.linspace(0, 1, GRID); v = np.linspace(0, 1, GRID)
    U, V = np.meshgrid(u, v, indexing="ij")
    P00, P10, P11, P01 = B(np.array([0.0]))[0], B(np.array([1.0]))[0], T(np.array([1.0]))[0], T(np.array([0.0]))[0]
    Bu, Tu = B(u), T(u); Lv, Rv = L(v), R(v)
    X = ((1 - V)[..., None] * Bu[:, None, :] + V[..., None] * Tu[:, None, :]
         + (1 - U)[..., None] * Lv[None, :, :] + U[..., None] * Rv[None, :, :]
         - ((1 - U) * (1 - V))[..., None] * P00 - (U * (1 - V))[..., None] * P10
         - (U * V)[..., None] * P11 - ((1 - U) * V)[..., None] * P01)
    xu = np.diff(X, axis=0)[:, :-1]; xv = np.diff(X, axis=1)[:-1, :]
    J = xu[..., 0] * xv[..., 1] - xu[..., 1] * xv[..., 0]
    ok = (J > 0).all() or (J < 0).all()
    return bool(ok), "ok" if ok else "Jacobian changes sign"


def layer_patches(outer, holes, mode):
    material = Polygon(outer, [h for h in holes])
    if not material.is_valid:
        material = material.buffer(0)
    lines = [LineString(outer + [outer[0]])] + [LineString(h + [h[0]]) for h in holes]
    boundary = unary_union(lines)
    cuts = reflex_cuts(outer, boundary, material)
    for hi, h in enumerate(holes):
        others = unary_union(lines + cuts)
        angles = ANGLES if mode == 2 else [0, 30, 45, 60]
        done = None
        for a in angles:
            first = hole_cuts(h, others, material, a)
            if first is None:
                continue
            if mode == 4:
                second = hole_cuts(h, unary_union(lines + cuts + first), material, a + 90)
                if second is None:
                    continue
                first = first + second
            done = first
            break
        if done is None:
            return None, "no admissible cuts"
        cuts += done
    regions = [r for r in polygonize(unary_union(lines + cuts))
               if r.area > 1e-6 and material.contains(r.representative_point())]
    results = [coons_valid(r) for r in regions]
    return regions, results


def body(recipe, mode):
    outer = [tuple(map(float, v)) for v in recipe["outer"]["vertices"]]
    h = recipe["height_mm"]
    through = [contour(o) for o in recipe["operations"] if o["z_interval_mm"] == [0, h]]
    partial = [contour(o) for o in recipe["operations"] if o["z_interval_mm"] != [0, h]]
    total, bad = 0, 0
    layers = [through + partial] + ([through] if partial else [])
    for holes in layers:
        regions, results = layer_patches(outer, holes, mode)
        if regions is None:
            return None, results
        total += len(regions)
        bad += sum(1 for ok, _ in results if not ok)
    return total, bad


if __name__ == "__main__" and not os.environ.get("MERGE"):
    corpus, sizes = sys.argv[1], sys.argv[2]
    print("| body | current blocks | 2 per hole: patches (Coons failures) | 4 per hole: patches (failures) |")
    print("|---|---|---|---|")
    for f in sorted(glob.glob(os.path.join(corpus, "gen*.recipe.json"))):
        name = os.path.basename(f)[:5]
        recipe = json.load(open(f))
        current = len(json.load(open(os.path.join(sizes, name + ".json")))["blocks"])
        cells = []
        for mode in (2, 4):
            n, bad = body(recipe, mode)
            cells.append(f"{n} ({bad})" if n is not None else f"refused: {bad}")
        print(f"| {name} | {current} | {cells[0]} | {cells[1]} |")


def merged(regions):
    """Greedy: merge two adjacent valid regions while the union stays a valid
    Coons patch (simply connected, Jacobian of one sign)."""
    regions = list(regions)
    changed = True
    while changed:
        changed = False
        for i in range(len(regions)):
            for j in range(i + 1, len(regions)):
                a, b = regions[i], regions[j]
                shared = a.boundary.intersection(b.boundary)
                if shared.length < 1e-6:
                    continue
                u = unary_union([a, b])
                if u.geom_type != "Polygon":
                    continue
                if coons_valid(u)[0] and coons_valid(a)[0] and coons_valid(b)[0]:
                    regions[i] = u
                    del regions[j]
                    changed = True
                    break
            if changed:
                break
    return regions


def body_merged(recipe):
    outer = [tuple(map(float, v)) for v in recipe["outer"]["vertices"]]
    h = recipe["height_mm"]
    through = [contour(o) for o in recipe["operations"] if o["z_interval_mm"] == [0, h]]
    partial = [contour(o) for o in recipe["operations"] if o["z_interval_mm"] != [0, h]]
    total, bad = 0, 0
    for holes in [through + partial] + ([through] if partial else []):
        regions, _ = layer_patches(outer, holes, 4)
        if regions is None:
            return None, None
        if partial:  # keep layers conforming: no merge across the pocket layer split
            total += len(regions); bad += sum(1 for r in regions if not coons_valid(r)[0]); continue
        regions = merged(regions)
        total += len(regions); bad += sum(1 for r in regions if not coons_valid(r)[0])
    return total, bad


if os.environ.get("MERGE"):
    corpus, sizes = sys.argv[1], sys.argv[2]
    print("| body | 4 per hole then merged: patches (failures) |")
    for f in sorted(glob.glob(os.path.join(corpus, "gen*.recipe.json"))):
        n, bad = body_merged(json.load(open(f)))
        print(f"| {os.path.basename(f)[:5]} | {n} ({bad}) |")
