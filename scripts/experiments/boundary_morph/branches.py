"""Local annular guides keyed by sublevel ancestry. No chart over a fusion."""

from dataclasses import dataclass
from itertools import groupby
import numpy as np
from morph import isolines
from medial import competition, metric_groups
from section_mesh import need, area, roll


@dataclass(frozen=True)
class Band:
    holes: tuple
    low: float
    high: float


@dataclass(frozen=True)
class Junction:
    inputs: tuple
    output: tuple
    low: float
    high: float
    level: float


def intervals(guide, buffer):
    # Collapse simultaneous unions into a multi-way event per affected set.
    # No zero-duration artificial branch between two equal saddle levels.
    need(0 < buffer < 0.5, "transition fraction")
    groups = [(t, list(es)) for t, es in groupby(guide.merges, key=lambda e: e[0])]
    times = [0] + [t for t, _ in groups] + [1]
    live = {(i,): 0.0 for i in range(1, len(guide.rims))}
    bands = []
    gaps = []
    for i, (t, events) in enumerate(groups, 1):
        width = buffer * min(t - times[i - 1], times[i + 1] - t)
        lo, hi = t - width, t + width
        need(lo < t < hi, "indistinguishable events")
        sources = {s: (s,) for s in live}
        for _, _, a, b in events:
            lhs = tuple(sorted(a))
            rhs = tuple(sorted(b))
            sources[tuple(sorted(lhs + rhs))] = sources.pop(lhs) + sources.pop(rhs)
        for out, ins in sources.items():
            if len(ins) == 1:
                continue
            for key in ins:
                bands.append(Band(key, live.pop(key), lo))
            live[out] = hi
            gaps.append(Junction(ins, out, lo, hi, t))
    need(len(live) == 1, "disconnected exterior")
    bands.extend(Band(s, t, 1.0) for s, t in live.items())
    return bands, gaps


def paths(guide):
    # Pick a strictly rising path from each inner contour to the outside.
    # Its intersection with any regular level is a unique seam point.
    tri, xy, h = guide.tri, guide.points, guide.phi
    e = np.vstack((tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]))
    i, j = np.vstack((e, e[:, ::-1])).T
    slope = (h[j] - h[i]) / np.linalg.norm(xy[i] - xy[j], axis=1)
    order = np.lexsort((j, -slope, i))
    starts = order[np.r_[True, np.diff(i[order]) != 0]]
    need(np.array_equal(i[starts], np.arange(len(h))), "missing star")
    result = {}
    for k in range(1, len(guide.rims)):
        boundary = np.flatnonzero(guide.labels == k)
        p = boundary[np.argmax(slope[starts[boundary]])]
        path = [p]
        while h[p] < 1:
            q = j[starts[p]]
            need(h[q] > h[p], "flat transport path")
            path.append(q)
            p = q
        result[k] = np.array(path)
    return result


def membership(guide, routes, value):
    # Label by exact topological edge keys, never by loop count or proximity.
    cycles = isolines(guide.points, guide.tri, guide.phi, value, provenance=True)
    hits = {
        e: (k, i) for k, (_, edges) in enumerate(cycles) for i, e in enumerate(edges)
    }
    marks = [{} for _ in cycles]
    for k, path in routes.items():
        i = np.searchsorted(guide.phi[path], value)
        idx, pos = hits[tuple(sorted(path[i - 1 : i + 1]))]
        marks[idx][k] = pos
    result = {}
    for (p, _), seams in zip(cycles, marks):
        need(seams, "unlabelled island")
        key = tuple(sorted(seams))
        result[key] = np.roll(p, -seams[key[0]], axis=0)
    expected = len(routes) - sum(v < value for v, *_ in guide.merges)
    need(expected == len(result), "unexpected topology")
    return result


def rim_at(loop, point):
    # Mesh boundary vertices may have been inserted on a straight chord.
    d = roll(loop) - loop
    alpha = np.clip(((point - loop) * d).sum(1) / (d * d).sum(1), 0, 1)
    err = np.linalg.norm(loop + alpha[:, None] * d - point, axis=1)
    i = int(err.argmin())
    need(err[i] <= np.linalg.norm(d, axis=1).max() * 1e-10, "path misses rim")
    return np.vstack((point, np.roll(loop, -i - 1, axis=0)))


def resample(p, n):
    # Keep one representative of an inserted seam at an existing vertex.
    p = p[np.linalg.norm(p - roll(p), axis=1) > 0]
    if area(p) < 0:
        p = np.roll(p[::-1], 1, axis=0)
    s = np.r_[0, np.cumsum(np.linalg.norm(roll(p) - p, axis=1))]
    q = np.arange(n) * s[-1] / n
    return np.column_stack([np.interp(q, s, np.r_[coord, coord[0]]) for coord in p.T])


class Branches:
    def __init__(self, guide, buffer=0.2):
        self.guide = guide
        proposed, self.transitions = intervals(guide, buffer)
        self.contacts = competition(guide)
        common = metric_groups(len(guide.rims) - 1, self.contacts)
        self.bands = [band for band in proposed if band.holes in common]
        self.reserved = [band for band in proposed if band.holes not in common]
        self.routes = paths(guide)
        self.cache = {}

    def loop(self, band, value):
        need(
            band in self.bands and band.low <= value <= band.high, "not a regular band"
        )
        g = self.guide
        key = band.holes
        if value in (0, 1):
            at_start = value == 0
            route = self.routes[key[0]]
            return rim_at(
                g.collars[key[0] if at_start else 0],
                g.points[route[0 if at_start else -1]],
            )
        if value not in self.cache:
            self.cache[value] = membership(g, self.routes, value)
        need(key in self.cache[value], "component changed")
        return self.cache[value][key]

    def connect(self, source, target, values, n):
        """No interpolation from equal counts alone, or across a birth/death."""
        need(
            len(source) == len(set(source)) and sorted(source) == sorted(target),
            "different ancestry",
        )
        key = tuple(sorted(source))
        live = [b for b in self.bands if b.holes == key]
        need(len(live) == 1, "no common regular band")
        return self.grid(live[0], values, n)

    def grid(self, band, values, n):
        need(
            n >= 3 and len(values) >= 2 and (np.diff(values) > 0).all(),
            "invalid stations",
        )
        return np.stack([resample(self.loop(band, t), n) for t in values])
