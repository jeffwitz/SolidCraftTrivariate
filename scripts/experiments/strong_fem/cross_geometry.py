"""An exact circular cut across a rectangular pad edge, offline only."""

from fractions import Fraction as F
from itertools import product
from math import acos, isqrt, lcm, pi
import json
from pathlib import Path
from level_body import parse as two_boxes


def commands(k):
    return json.loads(Path(__file__).with_name("crossing.json").read_text())[k]


def parse(cmd):
    if len(cmd) != 3 or cmd[-1]["command"] != "solid.cylinder":
        raise ValueError("two boxes and a cylindrical cut required")
    d = two_boxes(cmd[:2])
    tool = cmd[-1]["params"]
    x, y, z = tool["base"]
    r = tool["radius"]
    (a, b), (c, e) = d["foot"]
    g = y - c
    delta = a - x
    if (
        cmd[1]["params"]["operation"] != "join"
        or tool["operation"] != "cut"
        or z != 0
        or tool["height"] != d["H"] + d["h"]
    ):
        raise ValueError("through cut of an added pad required")
    if not all(type(v) is int for v in (x, y, r)) or not (
        0 < r < g and 0 <= 5 * delta <= 3 * r and y + g == e and 0 < x - g < x + g < b
    ):
        raise ValueError("unsupported footprint or bore location")
    s = isqrt(r * r - delta * delta)
    if s * s != r * r - delta * delta:
        raise ValueError("nonintegral half chord")
    segment = r * r * acos(delta / r) - delta * s
    area = d["area"] - segment
    xc = (d["area"] * (a + b) / 2 - x * segment - 2 * s**3 / 3) / area
    volume = d["V"] - d["H"] * pi * r * r - d["h"] * segment
    del d["boxes"]
    d.update(
        x=x, y=y, r=r, g=g, delta=delta, s=s, area=area, centroid=(xc, y), V=volume
    )
    return d


def tile(rows):
    # A common homogeneous scale has no effect on the rational map.
    points = [p for row in rows for p in row]
    scale = lcm(*(a.denominator for p in points for a in p))
    return dict(
        d=[1, len(rows[0]) - 1, 1], net=[[int(v * scale) for v in p] for p in points]
    )


def sector(d, left, right, a, b):
    # Squaring a linear complex polynomial gives a homogeneous circle arc.
    def inner(u, v):
        p, q = u
        m, n = v
        w = p * m + q * n
        return (
            d["x"] * w + d["r"] * (p * m - q * n),
            d["y"] * w + d["r"] * (p * n + q * m),
            w,
        )

    def outer(t):
        return (
            d["x"] + (1 - t) * a[0] + t * b[0],
            d["y"] + (1 - t) * a[1] + t * b[1],
            1,
        )

    return tile(
        [
            [inner(left, left), inner(left, right), inner(right, right)],
            [outer(t) for t in (0, F(1, 2), 1)],
        ]
    )


def ring(d):
    g, h = d["g"], d["delta"]
    t = F(d["s"], d["r"] + h)
    scale = F(3, 4) if t > F(3, 4) else F(1)
    upper = [
        ((1, 0), (g, 0)),
        ((1, t / 2), (g, g)),
        ((scale, t * scale), (h, g)),
        ((F(1, 2), 1), (-g, g)),
        ((0, 1), (-g, 0)),
    ]
    for (p, a), (q, b) in zip(upper, upper[1:]):
        inside = min(a[0], b[0]) >= h
        yield sector(d, p, q, a, b), inside
        yield (
            sector(d, (q[0], -q[1]), (p[0], -p[1]), (b[0], -b[1]), (a[0], -a[1])),
            inside,
        )


def rectangle(u, v):
    return tile([[(x, y, 1) for y in v] for x in u])


def sections(d):
    x, y, g = d["x"], d["y"], d["g"]
    (a, b), (c, e) = d["foot"]
    low = []
    high = []
    links = []
    for patch, inside in ring(d):
        if inside:
            links.append((len(low), len(high), F(1)))
            high.append(patch)
        low.append(patch)
    xs = [0, x - g, a, x + g, d["L"]]
    for u, v in product(zip(xs, xs[1:]), [(0, c), (e, d["D"])]):
        low.append(rectangle(u, v))
    for v in [(c, y), (y, e)]:
        low.append(rectangle((0, x - g), v))
        links.append((len(low), len(high), F(b - x - g, d["L"] - x - g)))
        low.append(rectangle((x + g, d["L"]), v))
        high.append(rectangle((x + g, b), v))
    return low, high, links
