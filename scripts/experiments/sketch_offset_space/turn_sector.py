"""One transverse reversal inside a single first-hit branch of the other cut."""

import numpy as np
from scipy.optimize import brentq
from history import require, extrema, roots


def intervals(arcs):
    for c in arcs:
        t = [0.0, *roots(c, 0, 1), 1.0]
        for a, b in zip(t, t[1:]):
            yield c, a, b, *sorted([c(a)[0], c(b)[0]])


def inverse(piece, x):
    c, a, b, left, right = piece
    require(left <= np.min(x) and np.max(x) <= right, "branch changed")
    sign = np.sign(c(b)[0] - c(a)[0])
    lo = np.full_like(x, a, dtype=float)
    hi = np.full_like(x, b, dtype=float)
    for _ in range(52):
        mid = (lo + hi) / 2
        mask = (c(mid)[..., 0] - x) * sign < 0
        lo = np.where(mask, mid, lo)
        hi = np.where(mask, hi, mid)
    return c((lo + hi) / 2)[..., 1]


def normal(tangent):
    v = np.stack([-tangent[..., 1], tangent[..., 0]], axis=-1)
    size = np.linalg.norm(v, axis=-1, keepdims=True)
    require(np.all(size > 0), "stationary tangent")
    return v / size


class Turn:
    def __init__(self, d):
        self.d = d
        x, i, t = extrema(d.side)[0]
        arc = d.side[i]
        prev = d.side[i - 1]
        self.tip = arc(t)
        self.t = t
        require(
            0 < t < 1
            and arc(t, 1)[1] > 0
            and len(roots(arc, 0, 1)) == 1
            and not len(roots(prev, 0, 1)),
            "unsupported turn",
        )
        pieces = list(intervals(d.bore))
        hits = sorted(
            (float(inverse(p, x)), j) for j, p in enumerate(pieces) if p[3] < x < p[4]
        )
        require(
            len(hits) == 2 and hits[0][0] < hits[1][0] < d.depth, "no paired crossing"
        )
        self.hit = pieces[hits[0][1]]
        # Stop before the next projection event. No cut is placed at the reversal.
        stations = sorted({v for p in pieces for v in p[3:]})
        require(x not in stations, "coincident Boolean events")
        left = max(v for v in stations if v < x)
        right = min(v for v in stations if v > x)
        guard = (x - left) * 0.7
        stop = x + 0.8 * (min(right, arc(1.0)[0], prev(0.0)[0]) - x)
        require(guard > 2 * d.bevel and stop > arc(0.0)[0], "empty turning sector")
        # Any additional side-tool arc in the sector would invalidate the
        # wall-to-transition chart, even with an unchanged bore hit count.
        require(
            all(
                a >= stop
                for c, _, _, a, _ in intervals(d.side)
                if c is not arc and c is not prev
            ),
            "additional side branch",
        )
        low = brentq(lambda q: prev(q)[0] - stop, 0.0, 1.0)
        high = brentq(lambda q: arc(q)[0] - stop, t, 1.0)
        self.sides = [(prev, low, 1.0), (arc, 0.0, high)]
        self.bounds = left, right
        self.stop = stop
        self.guard = guard
        self.radius = stop - x + guard
        self.center = np.array([stop, self.tip[1]])
        self.bottom, self.top = d.box[2] - [0, d.radius]
        require(
            self.bottom < prev(low)[1] < self.tip[1] < arc(high)[1] < self.top,
            "bad cut ports",
        )
        require(d.box[0, 0] < x - guard and stop < d.box[0, 1], "outside stock")
        # At a nearly tangent original joint use one shared normal for the bevel.
        self.join = normal(prev(1.0, 1)) + normal(arc(0.0, 1))
        require(np.linalg.norm(self.join) > 0, "opposed tangents")
        self.join /= np.linalg.norm(self.join)
        require(
            np.linalg.norm(self.join - normal(arc(0.0, 1))) < 0.002,
            "non-tangent sketch junction",
        )

    def rows(self, j, q):
        c, a, b = self.sides[j]
        t = a + (b - a) * q
        wall = c(t)
        tangent = c(t, 1)
        n = normal(tangent)
        # Use the same normal at the common end without modifying the wall.
        delta = self.join - normal(c(a if j else b, 1))
        n = n + (q if not j else 1 - q)[:, None] ** 3 * delta
        theta = np.arctan2(wall[:, 1] - self.center[1], self.center[0] - wall[:, 0])
        span = np.where(theta >= 0, self.top - self.tip[1], self.tip[1] - self.bottom)
        outer = self.center + np.column_stack(
            [-self.radius * np.cos(theta), span * np.sin(theta)]
        )
        out_normal = normal(
            np.column_stack([self.radius * np.sin(theta), span * np.cos(theta)])
        )
        return wall, n, outer, out_normal
