"""Offline closed profile extraction and ruled annulus proposal, XY stock frame."""

from fractions import Fraction as F
from math import comb
import numpy as np
from cross_geometry import tile, rectangle
from level_body import parse as boxes


def cubic(points):
    """Uniform periodic cubic B-spline, one Bezier extraction per simple knot interval."""
    if len(points) < 4 or any(
        len(p) != 2 or any(type(x) is not int for x in p) for p in points
    ):
        raise ValueError("integer planar controls required")
    ring = [np.array([F(x), F(y), F(1)], object) for x, y in points]
    for i, b in enumerate(ring):
        a, c, d = ring[i - 1], ring[(i + 1) % len(ring)], ring[(i + 2) % len(ring)]
        yield [
            (a + 4 * b + c) / 6,
            (2 * b + c) / 3,
            (b + 2 * c) / 3,
            (b + 4 * c + d) / 6,
        ]


def conic(center, rx, ry):
    """Square homogeneous half-angle coordinates before affine scaling."""
    x, y = center
    if not all(type(v) is int for v in (x, y, rx, ry)) or min(rx, ry) <= 0:
        raise ValueError("positive integral radii required")

    def point(a, b):
        (p, q), (r, s) = a, b
        w = p * r + q * s
        return np.array(
            [F(x * w + rx * (p * r - q * s)), F(y * w + ry * (p * s + q * r)), F(w)],
            object,
        )

    half = [(2, 0), (2, 1), (1, 1), (1, 2), (0, 2)]
    turns = half + [(-p, q) for p, q in reversed(half[:-1])]
    for a, b in zip(turns, turns[1:]):
        yield [point(a, a), point(a, b), point(b, b)]


def extract(cmd):
    p = cmd["params"]
    match cmd["command"]:
        case "sketch.spline.control_point" if (
            p.get("periodic") is True
            and p.get("degree") == 3
            and set(p) == {"periodic", "degree", "points"}
        ):
            return list(cubic(p["points"]))
        case "sketch.circle.center" if set(p) == {"center", "radius"}:
            return list(conic(p["center"], p["radius"], p["radius"]))
        case "sketch.ellipse" if set(p) == {"center", "major", "minor_radius"}:
            a, b = p["major"]
            x, y = p["center"]
            if b == y and a - x > p["minor_radius"]:
                return list(conic((x, y), a - x, p["minor_radius"]))
    raise ValueError("unsupported profile")


def check_ring(arcs, frame):
    # Positive Bernstein coefficients for det(X-CW, (X-CW)') and
    # a single transverse crossing of the positive horizontal ray.
    center = np.array([F(left + r, 2) for left, r in frame], object)
    turns = 0
    for i, arc in enumerate(arcs):
        if not np.array_equal(arcs[i - 1][-1], arc[0]):
            raise ValueError("broken seam")
        for x, y, w in arc:
            if w <= 0 or not all(a * w < t < b * w for t, (a, b) in zip((x, y), frame)):
                raise ValueError("control outside frame")
        r = np.array([p[:2] - center * p[2] for p in arc])
        n = len(r) - 1
        coef = [0] * (2 * n)
        for j, (x, y) in enumerate(r):
            for k, (dx, dy) in enumerate(np.diff(r, axis=0)):
                coef[j + k] += comb(n, j) * comb(n - 1, k) * (x * dy - y * dx)
        if min(coef) <= 0:
            raise ValueError("unproved angular monotonicity")
        # A span in a strict half-plane cannot make a half-turn.
        if not any(min(col) > 0 or max(col) < 0 for col in r.T):
            raise ValueError("wide span")
        if r[0, 1] <= 0 < r[-1, 1] and min(r[:, 0]) > 0:
            turns += 1
    if turns != 1:
        raise ValueError("wrong winding")


def surround(arcs, frame):
    """Assign the closest ray to each corner. Project other knots to that side."""
    pts = [p[0][:2] / p[0][2] for p in arcs]
    (left, r), (b, t) = frame
    corners = [(r, t), (left, t), (left, b), (r, b)]
    rays = [(F(2 * x - left - r, r - left), F(2 * y - b - t, t - b)) for x, y in pts]
    keys = []
    for dx, dy in [(1, 1), (-1, 1), (-1, -1), (1, -1)]:
        keys.append(
            min(
                (abs(x * dy - y * dx) / (x * dx + y * dy), i)
                for i, (x, y) in enumerate(rays)
                if x * dx + y * dy > 0
            )[1]
        )
    out = [None] * len(pts)
    for j, start in enumerate(keys):
        end = keys[(j + 1) % 4]
        axis = j % 2
        for offset in range((end - start) % len(pts)):
            i = (start + offset) % len(pts)
            p = list(corners[j])
            if offset:
                p[axis] = pts[i][axis]
            if out[i] is not None:
                raise ValueError("folded surround")
            out[i] = tuple(p)
    if None in out:
        raise ValueError("missing corner")
    return out


def annulus(arcs, frame, edge):
    check_ring(arcs, frame)
    out = surround(arcs, frame)
    for arc, a, b in zip(arcs, out, out[1:] + out[:1]):
        if not (
            a[0] == b[0]
            and (b[1] - a[1]) * (a[0] - sum(frame[0]) * F(1, 2)) > 0
            or a[1] == b[1]
            and (a[0] - b[0]) * (a[1] - sum(frame[1]) * F(1, 2)) > 0
        ):
            raise ValueError("reversed outer interval")
        side = [x - edge * w for x, y, w in arc]
        if min(side) >= 0 and min(a[0], b[0]) >= edge:
            above = True
        elif max(side) <= 0 and max(a[0], b[0]) <= edge:
            above = False
        else:
            raise ValueError("unresolved pad intersection")
        n = len(arc) - 1
        outer = [
            (*(u + F(j, n) * (v - u) for u, v in zip(a, b)), 1) for j in range(n + 1)
        ]
        yield tile([arc, outer]), above, a, b


def sections(d):
    (left, r), (b, t) = d["frame"]
    low, high, links = [], [], []
    for patch, above, a, c in annulus(d["arcs"], d["frame"], d["foot"][0][0]):
        if above:
            links.append((len(low), len(high), F(1)))
            high.append(patch)
        low.append(patch)
        if a[0] == c[0]:
            u = (0, left) if a[0] == left else (r, d["L"])
            v = sorted([a[1], c[1]])
        else:
            u = sorted([a[0], c[0]])
            v = (0, b) if a[1] == b else (t, d["D"])
        low.append(rectangle(u, v))
    low.extend(
        rectangle(u, v) for u in [(0, left), (r, d["L"])] for v in [(0, b), (t, d["D"])]
    )
    return low, high, links


def moments(arcs, edge):
    # Green integrals using x-edge, so the clipping chord contributes zero.
    t, w = np.polynomial.legendre.leggauss(32)
    t = (t + 1) / 2
    from trace import basis1

    m = np.zeros(3)
    for arc in arcs:
        a = np.array(arc, float)
        if max(a[:, 0] - edge * a[:, 2]) <= 0:
            continue
        n = len(a) - 1
        X, Y, W = (basis1(n, t) @ a).T
        _, dy, dw = (n * basis1(n - 1, t) @ np.diff(a, axis=0)).T
        x, y = X / W - edge, Y / W
        m += np.array([x, x * (edge + x / 2), x * y]) @ ((dy - y * dw) / W * w / 2)
    return m


def parse(cmd):
    d = boxes(cmd[:2])
    if (
        len(cmd) != 6
        or cmd[1]["params"]["operation"] != "join"
        or cmd[2]["command"] != "sketch.create"
        or cmd[2]["params"].get("plane") != "XY"
        or set(cmd[2]["params"]) - {"plane", "name"}
        or cmd[4] != {"command": "sketch.finish", "params": {}}
        or cmd[5]
        != {
            "command": "solid.extrude",
            "params": {"distance": d["H"] + d["h"], "operation": "cut"},
        }
    ):
        raise ValueError("expected XY through cut on joined boxes")
    arcs = extract(cmd[3])
    (a, b), (c, e) = d["foot"]
    left = a if min(x - a * w for arc in arcs for x, y, w in arc) > 0 else 2 * a - b
    if left <= 0:
        raise ValueError("insufficient stock")
    d.update(frame=((left, b), (c, e)), arcs=arcs)
    _, high, _ = sections(d)
    if not high:
        raise ValueError("no pad intersection")
    total = moments(arcs, 0)[0]
    part, mx, my = moments(arcs, a)
    area = d["area"] - part
    centroid = (
        (d["area"] * (a + b) / 2 - mx) / area,
        (d["area"] * (c + e) / 2 - my) / area,
    )
    d.update(area=area, centroid=centroid, V=d["V"] - d["H"] * total - d["h"] * part)
    return d
