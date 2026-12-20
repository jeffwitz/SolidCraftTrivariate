"""Offline exact insert: two transition hexes and one triangular prism.

Input is the untreated certified U1 body, not a joined STEP, point cloud
or a fitted recreation. Nothing here edits a document or creates a format.
"""

from dataclasses import dataclass
from math import isqrt
import numpy as np
from src.exact.bernstein import Q, cross, derivative, dot, elevate, mul
from src.exact.box_bounds import certify, same


def circle(rail):
    p = rail[:, :2] / rail[:, 3:]
    t, s = p[1] - p[0], p[-1] - p[-2]
    normal = np.array([-t[1], t[0]])
    if not normal @ s:
        raise ValueError("parallel end normals")
    o = p[0] + normal * (((p[-1] - p[0]) @ s) / (normal @ s))
    d = p[0] - o
    dd = d @ d
    r = Q(isqrt(dd.numerator), isqrt(dd.denominator))
    if r * r != dd or not r:
        raise ValueError("not rational radius")
    return o, r


def speed(rail, o, r):
    w = rail[:, 3]
    a = rail[:, :2] - w[:, None] * o
    square = mul(w, w) * r**2
    if min(w) <= 0 or not np.array_equal(dot(a, a), square):
        raise ValueError("not one circle")
    omega = elevate(cross(a, derivative(a)), len(square) - 1) / square
    if min(omega) <= 0:
        raise ValueError("angular speed not proved")
    return min(omega), max(omega)


def triangle(p, a, c, rolled, n):
    # Triangular Bernstein indices i,j,n-i-j. u points to the wall,
    # v to the top. P is the material-side apex, not the old sharp edge.
    # Direct coefficients of (u + u²v/2, v + uv, 1 - u²v/2)
    # at degree n. Setting both corrections to zero gives the bevel.
    if n < 3:
        raise ValueError("need at least cubic degree")
    net = {}
    for i in range(n + 1):
        for j in range(n - i + 1):
            b = Q(i * (i - 1) * j, 2 * n * (n - 1) * (n - 2)) if rolled else Q(0)
            x, y, d = (
                Q(i, n) + b,
                Q(j, n) + (Q(i * j, n * (n - 1)) if rolled else 0),
                1 - b,
            )
            net[i, j] = d * p + x * (a - p) + y * (c - p)
    return net


@dataclass
class Sector:
    lower: np.ndarray
    outer: np.ndarray
    wedge: dict
    # Certified det lower and condition squared upper per unit right prism.
    prism_bounds: tuple
    hex_bounds: tuple


def replace(h, o, r, a, b, rolled, n):
    if min(a, b) <= 0 or (rolled and a != b):
        raise ValueError("invalid setbacks")
    if h.shape[0] != 3 or h.shape[2:] != (3, 4) or np.any(h[..., 3] <= 0):
        raise ValueError("need positive ruled sweep")
    if not np.array_equal(
        2 * h[:, :, 1], h[:, :, 0] + h[:, :, 2]
    ) or not np.array_equal(h[:, :, 0, (0, 1, 3)], h[:, :, 2, (0, 1, 3)]):
        raise ValueError("need straight sweep")
    for k in (0, -1):
        if np.any(h[:, :, k, 2] * h[0, 0, k, 3] != h[:, :, k, 3] * h[0, 0, k, 2]):
            raise ValueError("need planar station")
    low, high = h[0, :, 0], h[0, :, -1]
    lo, hi = speed(high, o, r)
    w = high[:, 3]
    if min((high[:, 2] - low[:, 2]) / w) <= b:
        raise ValueError("below terminal layer")
    back, far = h[-1, :, 0], h[-1, :, -1]
    bw = back[:, 3]
    delta = back[:, :2] - bw[:, None] * o
    if min(dot(delta, delta) - (r + a) ** 2 * mul(bw, bw)) <= 0:
        raise ValueError("outer clearance unproved")
    wall, land = high.copy(), high.copy()
    wall[:, 2] -= b * w
    land[:, :2] += (a / r) * (high[:, :2] - w[:, None] * o)
    p = land.copy()
    p[:, 2] -= b * w
    # Lower and outer quadrilaterals share the complete P--back side.
    lower = np.stack([[low, wall], [back, p]]).transpose(0, 2, 1, 3)
    outer = np.stack([[p, land], [back, far]]).transpose(0, 2, 1, 3)
    prism = triangle(p, wall, land, rolled, n)
    if not (
        same(lower[:, :, 0], h[:, :, 0])
        and same(outer[-1], h[-1])
        and same(lower[-1], outer[::-1, :, 0].swapaxes(0, 1))
        and same(np.stack([prism[i, 0] for i in range(n + 1)]), lower[::-1, :, -1])
        and same(np.stack([prism[0, j] for j in range(n + 1)]).swapaxes(0, 1), outer[0])
    ):
        raise ValueError("protected or shared trace mismatch")
    # The right triangle reference has orthogonal legs. The transverse
    # singular values are enclosed by [1/2,7/2] before scaling for a roll.
    mn, mx = (a / 2, 7 * a / 2) if rolled else (min(a, b), max(a, b))
    ratio = max(mx, (r + a) * hi) / min(mn, r * lo)
    if ratio > 50:
        raise ValueError("prism conditioning not proved")
    proofs = []
    for tag, k in [("lower", lower), ("outer", outer)]:
        try:
            proofs.append(certify(k))
        except ValueError as ex:
            raise ValueError(f"{tag} transition: {ex}") from ex
    return Sector(lower, outer, prism, (a * b * r * lo, ratio**2), tuple(proofs))


def insert(body, wall, radial, axial, rolled=True):
    """Consume only a verified bare U1 volume. Return transient sectors."""
    names = {
        b["region"]["parent"]
        for b in body["boundary_regions"]
        if b["feature"] == wall
        and b["lineage"]["role"] in ("through_wall", "pocket_wall")
    }
    if not names or any(
        b["lineage"]["role"] in ("cap_chamfer", "cap_fillet")
        for b in body["boundary_regions"]
    ):
        raise ValueError("need one untreated bore")
    degree = max(3, max(max(p["degrees"]) for p in body["parents"]))
    result = {}
    centre = None
    seam = [set(), set()]
    for p in body["parents"]:
        if p["id"] not in names:
            continue
        if (
            p["degrees"][2] != 2
            or p["shape"][2] < 5
            or p["knots"][2][-4] != p["knots"][2][-5]
        ):
            raise ValueError("need a terminal Bezier span")
        h = np.array(p["controls"], object).reshape(*p["shape"], 4)[:, :, -3:] * Q(1)
        h /= h[0, 0, 0, 3]
        if centre is None:
            centre = circle(h[0, :, 0])
        sector = replace(h, *centre, Q(radial), Q(axial), rolled, degree)
        result[p["id"]] = sector
        for k in (0, -1):
            sig = (
                tuple(sector.lower[:, k].flat),
                tuple(sector.outer[:, k].flat),
                tuple(tuple(row[k]) for row in sector.wedge.values()),
            )
            if sig in seam[k]:
                raise ValueError("duplicate meridian")
            seam[k].add(sig)
    if names != result.keys() or seam[0] != seam[1]:
        raise ValueError("incomplete angular joins")
    return result
