"""Fan turns opposite scalar graph sheets. All coordinates in the stock frame."""

from dataclasses import dataclass
from math import ceil
import numpy as np
from profiles import Q, Profile, Trace, snap, require
from bevel import metric
from src.exact.bernstein import (
    align,
    interpolation,
    derivative,
    elevate,
    positive,
)


@dataclass(eq=False)
class Tile:
    # plane (x, height), angular and cross axes. For ordinary strips
    # x is affine on axis 0, independent of axis 1.
    p: np.ndarray
    zone: str
    moving: np.ndarray | None = None
    cap: bool = False
    edge: tuple | None = None


def linear(a, b, n):
    return [(a * (n - i) + b * i) / n for i in range(n + 1)]


def ordinary(a, b, low, high, zone):
    g, h = align(low, high)
    x = np.array(linear(a, b, len(g) - 1))
    return Tile(
        np.stack((np.stack((x, x), axis=1), np.stack((g, h), axis=1)), axis=2), zone
    )


def edge_move(tile, d, index):
    if d is not None:
        tile.moving = np.stack([d if i == index else d * 0 for i in (0, 1)], axis=1)


def arc_edge(tr, cut, d, eps, at_start, at_end):
    c = tr.row()
    if at_start or at_end:
        idx = 0 if at_start else -1
        require(abs(c[idx, 0] - cut) < eps / 16, "cap endpoint")
        c = c.copy()
        c[idx, 0] = cut
    w = None
    if d:
        # Offsets are measured against the original, not the chord.
        for deg in (6, 8, 10, 12, 16):
            w = d * (
                interpolation(deg)
                @ np.array([tr.rail.n(t) for t in linear(tr.start, tr.end, deg)])
            )
            tang = derivative(tr.row()) * (1 if tr.end > tr.start else -1)
            if metric(tang, w, d, eps):
                break
        else:
            raise ValueError("turn bevel metric proof")
    return c, w


def turn_quads(traces, cut, far, d, pad, eps):
    lengths = [
        np.linalg.norm(np.diff(t.row().astype(float), axis=0), axis=1).sum()
        for t in traces
    ]
    n = max(1, min(3, round(4 * lengths[0] / sum(lengths))))
    seg = []
    for t, count in zip(traces, (n, 4 - n)):
        pts = linear(t.start, t.end, count)
        seg.extend(Trace(t.rail, a, b) for a, b in zip(pts, pts[1:]))
    p, q = traces[0].row()[0, 1], traces[1].row()[-1, 1]
    mid = (p + q) / 2
    lower, upper = p - pad, q + pad
    outer = [(cut, lower), (far, lower), (far, mid), (far, upper), (cut, upper)]
    s = cut + (far - cut) / 6
    u, v = mid - (q - p) / 6, mid + (q - p) / 6
    inner = [(cut, u), (s, u), (s, mid), (s, v), (cut, v)]
    tiles = []
    for i, t in enumerate(seg):
        c, w = arc_edge(t, cut, d, eps, i == 0, i == 3)

        def line(points):
            return elevate(np.array(points[i : i + 2]), 3)

        tile = Tile(
            np.stack((c, line(outer)), axis=1),
            "turn",
            cap=True,
            edge=(t.rail.name, t.start, t.end, 0),
        )
        edge_move(tile, w, 0)
        tiles.append(tile)
        if d:
            tiles.append(Tile(np.stack((line(inner), c), axis=1), "plug", cap=True))
    if d:
        for low_coord, h in [(u, mid), (mid, v)]:
            tiles.append(
                Tile(
                    np.array([[[cut, low_coord], [cut, h]], [[s, low_coord], [s, h]]]),
                    "plug",
                    cap=True,
                )
            )
    return tiles, lower, upper


@dataclass
class End:
    which: int
    cut: Q
    far: Q
    tiles: list
    low: Q
    high: Q

    def bounds(self):
        return min(self.cut, self.far), max(self.cut, self.far)


class Sweep:
    def __init__(self, src, axis):
        self.stock = src
        self.axis = axis
        self.pad = src.layout_radius * Q(5, 8)
        self.eps = min(Q(1, 5000), src.depth / 1024)
        d = src.depth if axis else None
        self.profile = Profile(src.curves[axis], d, self.eps)
        self.ends = {}
        for sign, (_, _, v) in self.profile.ends.items():
            mid = self.pad * snap(v / self.pad, 16)
            cut = mid - sign * self.pad
            far = mid + sign * self.pad
            self.ends[sign] = End(
                axis,
                cut,
                far,
                *turn_quads(
                    self.profile.turn(sign, cut), cut, far, d, self.pad, self.eps
                ),
            )
        x, y, y0, y1, h = src.bounds
        r = src.layout_radius
        d = src.depth
        self.limits = (Q(0), h - r) if axis else (y0 + r, src.floor)
        # Every X slab must present the same subdivision to its neighbours.
        # Size on the short end caps where those lanes reach the miter.
        self.high_count = (
            4
            if axis
            else max(
                2,
                ceil(
                    (src.floor - min(t.high for t in self.ends.values()))
                    / min(3 * r, 24 * d)
                ),
            )
        )
        self.before = [] if axis else [(y0, y0 + d), (y0 + d, y0 + r)]
        self.after = (
            [(h - r, h - r / 2), (h - r / 2, h)]
            if axis
            else [
                (src.floor, (src.floor + y1 - r) / 2),
                ((src.floor + y1 - r) / 2, y1 - r),
                (y1 - r, y1 - d),
                (y1 - d, y1),
            ]
        )

    def events(self):
        lo, hi = self.ends[-1].cut, self.ends[1].cut
        return [r.c[0, 0] for r in self.profile.rails if lo < r.c[0, 0] < hi]

    def section(self, a, b):
        mid = (a + b) / 2

        def flat(v):
            return np.array([v, v])

        def plain(low_coord, h, z):
            return ordinary(a, b, flat(low_coord), flat(h), z)

        if self.ends[-1].cut < mid < self.ends[1].cut:
            bot, top = self.profile.graphs(a, b)
            lo = bot.heights - self.pad
            hi = top.heights + self.pad
            down = ordinary(a, b, lo, bot.heights, "band")
            up = ordinary(a, b, top.heights, hi, "band")
            for k, g, tile in [(1, bot, down), (0, top, up)]:
                tile.edge = (g.name, *g.interval, k)
                edge_move(tile, g.shift, k)
            parts = [down, up]
            if self.axis:
                rows = linear(bot.heights, top.heights, 6)
                parts.extend(
                    ordinary(a, b, rows[i], rows[j], "plug")
                    for i, j in [(0, 2), (2, 3), (3, 4), (4, 6)]
                )
        else:
            turn = self.ends[-1 if mid < self.ends[-1].cut else 1]
            lo = flat(turn.low)
            hi = flat(turn.high)
            if turn.bounds() == (a, b):
                parts = turn.tiles
            else:
                y = (turn.low + turn.high) / 2
                parts = [plain(turn.low, y, "flat"), plain(y, turn.high, "flat")]
        low_coord, h = self.limits
        low = linear(*align(flat(low_coord), lo), 6 if self.axis else 5)
        high = linear(*align(hi, flat(h)), self.high_count)
        tiles = [plain(u, v, "rim0") for u, v in self.before]
        tiles.extend(ordinary(a, b, u, v, "low") for u, v in zip(low, low[1:]))
        tiles.extend(parts)
        tiles.extend(ordinary(a, b, u, v, "high") for u, v in zip(high, high[1:]))
        for i, (u, v) in enumerate(self.after):
            tiles.append(plain(u, v, "rim1" if self.axis or i >= 2 else "rear"))
        for t in tiles:
            if not t.cap:
                require(positive(t.p[:, 1, 1] - t.p[:, 0, 1], 6), "negative cross lane")
        return tiles


def sections(src):
    x0, x1, y0, y1, h = src.bounds
    r = src.layout_radius
    for size in (src.radius, r):
        require(
            0 < src.depth < size / 2
            and y0 + size < src.floor < y1 - size
            and h > size
            and x0 + size < x1 - size,
            "treatment overlaps",
        )
    a, b = Sweep(src, 0), Sweep(src, 1)
    turns = sorted([t.bounds() for s in (a, b) for t in s.ends.values()])
    left = x0 + r
    right = x1 - r
    require(
        left + 2 * r < turns[0][0]
        and turns[-1][1] < right - 2 * r
        and all(u[1] < v[0] for u, v in zip(turns, turns[1:])),
        "turn spacing",
    )
    ev = sorted(
        set(
            [
                left,
                left + 2 * r,
                right - 2 * r,
                right,
                *a.events(),
                *b.events(),
                *[x for t in turns for x in t],
            ]
        )
    )

    def emit(u, v, depth=0):
        try:
            require(v - u <= 2 * r, "bulk spacing")
            s = a.section(u, v)
            t = b.section(u, v)
        except ValueError:
            if depth >= 6 or any(u < y and v > x for x, y in turns):
                raise
            m = (u + v) / 2
            yield from emit(u, m, depth + 1)
            yield from emit(m, v, depth + 1)
            return
        require(
            (u != left or x0 + src.radius < v) and (v != right or u < x1 - src.radius),
            "round crosses fixed station",
        )
        yield u, v, s, t

    for u, v in zip(ev, ev[1:]):
        yield from emit(u, v)
