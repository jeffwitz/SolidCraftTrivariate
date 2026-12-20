"""Metric opening collar from clockwise design cubics, offline only."""

from dataclasses import dataclass
import numpy as np
from src.exact.bernstein import (
    Q,
    cross,
    dot,
    mul,
    derivative,
    elevate,
    interpolation,
    positive,
    split,
    unit,
    value,
)


@dataclass(frozen=True)
class Strip:
    source: str
    interval: tuple
    wall: np.ndarray
    offset: np.ndarray  # displacement, not position
    bound: Q

    def nets(self, d):
        # axes (clock around opening, outward, depth into stock); polynomial W=1
        def line(s, z):
            return np.array([[x, y, z, Q(1)] for x, y in self.wall + s * self.offset])

        for start, end, a in [(0, d, 1), (d, 3 * d, 0)]:
            low = elevate(np.stack([line(a, start), line(0, end)]), 2)
            high = elevate(np.stack([line(3, start), line(3, end)]), 2)
            yield elevate(np.stack([low, high]), 2).transpose(2, 0, 1, 3)


def normal(v):
    return unit(np.array([-v[1], v[0]]))


def compatible(a, b):
    if not np.array_equal(a[-1], b[0]):
        raise ValueError("open profile")
    u, v = normal(a[-1] - a[-2]), normal(b[1] - b[0])
    if u @ v <= 0:
        raise ValueError("incompatible tangents")
    return unit(u + v)


def metric(t, w, d, tol):
    # ||w - d*rot(t)/|t||| < tol iff the positive offset projection
    # satisfies 4d² det(t,w)² > (|w|²+d²-tol²)² |t|².
    a = cross(t, w)
    b = dot(w, w) + d * d - tol * tol
    return positive(a, 10) and positive(
        4 * d * d * elevate(mul(a, a), 2 * (len(b) + len(t) - 2))
        - mul(mul(b, b), dot(t, t)),
        10,
    )


def quality(t, w, d, depth=0):
    # J has planar columns V=C'+s w', b w and height h. The bottom
    # parameter contributes shear g w, |g|<=1 in the first layer only.
    # Bound inverse via row2(inv planar) - (g/b)/h in its last column.
    u = np.concatenate((t, t + 3 * (1 << depth) * derivative(w)))
    det = min(x * y1 - y * x1 for x, y in u for x1, y1 in w)
    if det > 0:
        f = max(v @ v for v in u)
        g = max(v @ v for v in w)
        # Also bound the removed wedge in the planar frame before cutting.
        cap = max(
            (f + (b * b + shear) * g + h * h)
            * ((f / (b * b) + g) / (det * det) + (1 + Q(shear, b * b)) / (h * h))
            for b, h, shear in [(2, d, 1), (3, d, 1), (3, 2 * d, 0)]
        )
        if cap <= 2500:
            return cap
    if depth < 2:
        pieces = [quality(a, b, d, depth + 1) for a, b in zip(split(t), split(w))]
        if all(pieces):
            return max(pieces)
    return None


def strips(key, source, limits, center, d, tol, lo=Q(0), hi=Q(1), depth=0):
    # Quintic normal fit. The chord filter only determines the initial
    # refinement, never the validity of the fit.
    t = derivative(source)
    if max(v @ v for v in t) <= (10 * d) ** 2:
        samples = np.array(
            [limits[0], *[normal(value(t, Q(i, 5))) for i in range(1, 5)], limits[1]]
        )
        w = d * (interpolation(5) @ samples)
        curve = elevate(source, 5)
        tang = derivative(curve)
        ok = metric(t, w, d, tol)
        if ok:
            # Clockwise degree one for every interpolated front: the three
            # Bernstein rows in s must keep the same angular orientation.
            a, b = curve - center, curve + 3 * w - center
            u, v = tang, derivative(b)
            ok = all(
                positive(row, 8)
                for row in (cross(u, a), cross(v, b), cross(u, b) + cross(v, a))
            )
        k = quality(tang, w, d) if ok else None
        if k:
            yield Strip(key, (lo, hi), curve, w, k)
            return
    if depth >= 12:
        raise ValueError("unproved opening strip")
    a, b = split(source)
    middle = normal(a[-1] - a[-2])
    m = (lo + hi) / 2
    yield from strips(key, a, (limits[0], middle), center, d, tol, lo, m, depth + 1)
    yield from strips(key, b, (middle, limits[1]), center, d, tol, m, hi, depth + 1)


def winding_one(points, center):
    # Each restricted polynomial is in a sector strictly smaller than π.
    # Count positive ray crossings of the resulting chord polygon exactly.
    count = 0
    for p in points:
        a = p - center
        if min(a @ a[0]) <= 0:
            raise ValueError("polar chart too large")
        if a[0, 1] > 0 >= a[-1, 1] and a[0, 0] * a[-1, 1] < a[-1, 0] * a[0, 1]:
            count += 1
    if count != 1:
        raise ValueError("not one clockwise circuit")


def collar(sketch, d, approx, *, budget=1024):
    if d <= 0 or approx <= 0 or len(sketch) < 2:
        raise ValueError("invalid operation")
    ids = list(sketch)
    curves = list(sketch.values())
    if any(not key for key in ids) or any(
        c.shape != (4, 2) or not all(isinstance(v, Q) for v in c.flat) for c in curves
    ):
        raise ValueError("expected cubic rational data")
    joins = [compatible(curves[i - 1], c) for i, c in enumerate(curves)]
    center = sum((c.sum(axis=0) for c in curves)) / (4 * len(curves))
    result = []
    for i, c in enumerate(curves):
        for strip in strips(
            ids[i],
            c,
            (joins[i], joins[(i + 1) % len(joins)]),
            center,
            d,
            min(approx, d / 512),
        ):
            if 2 * len(result) + 2 > budget:
                raise ValueError("opening budget")
            result.append(strip)
    winding_one([s.wall for s in result], center)
    return result
