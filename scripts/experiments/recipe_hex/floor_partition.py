"""Disposable cross sections closing a single blind cut beyond the other sweep."""

from collections import defaultdict
from dataclasses import dataclass
from functools import cached_property
import numpy as np
from src.exact.bernstein import Q, align, elevate, derivative, mul
from layout import linear, sections
from crossing import pair_cell, block
from cross_archive import cells
from space import DATA
from maps import bern


@dataclass(eq=False)
class Panel:
    # Quad: matched lower/upper edges. Triangle: lower edge and one apex.
    a: np.ndarray
    b: np.ndarray
    turn: bool

    def __post_init__(self):
        if self.b.ndim == 2:
            self.a, self.b = align(self.a, self.b)
        c = self.b if self.tri else self.b[0]
        d = self.a[-1] - self.a[0]
        e = c - self.a[0]
        if d[0] * e[1] < d[1] * e[0]:
            self.a = self.a[::-1]
            if not self.tri:
                self.b = self.b[::-1]

    @property
    def tri(self):
        return self.b.ndim == 1

    @property
    def edges(self):
        h = self.b if self.tri else self.b[-1]
        out = [self.a, np.stack([self.a[-1], h])]
        if not self.tri:
            out.append(self.b[::-1])
            h = self.b[0]
        return out + [np.stack([h, self.a[0]])]

    @cached_property
    def slopes(self):
        # Control rows for derivatives in the *uncollapsed* reference.
        # For a triangle the independent envelope variables are edge
        # fraction u/(1-v) and (1-v)^(degree-1), both in [0,1].
        n = len(self.a) - 1
        if self.tri:
            chord = self.a[-1] - self.a[0]
            h = self.b - self.a[0]
            delta = self.a - elevate(self.a[[0, -1]], n)
            if n == 1:
                return np.array([[[chord, h]]])
            lo = np.tile(np.stack([chord, h]), (n, 1, 1))
            hi = np.stack((derivative(self.a), h - n * delta[:-1]), axis=1)
            return np.stack((lo, hi), axis=1)
        q = self.b - self.a
        return np.stack(
            [
                np.stack((elevate(derivative(c), n), q), axis=1)
                for c in (self.a, self.b)
            ],
            axis=1,
        )

    def chart(self, uv):
        u, v = uv.T
        n = len(self.a) - 1
        a = self.a.astype(float)
        b = self.b.astype(float)
        if self.tri:
            w = np.divide(u, 1 - v, out=np.zeros_like(u), where=v != 1)
            delta = a - np.linspace(a[0], a[-1], n + 1)
            y = (
                a[0]
                + u[:, None] * (a[-1] - a[0])
                + v[:, None] * (b - a[0])
                + (1 - v[:, None]) ** n * (bern(n)(w) @ delta)
            )
            t = (1 - v) ** (n - 1)
        else:
            w = u
            t = v
            y = (1 - v[:, None]) * (bern(n)(u) @ a) + v[:, None] * (bern(n)(u) @ b)
        s = self.slopes.astype(float)
        j = np.einsum(
            "pi,pj,ijab->pba", bern(len(s) - 1)(w), bern(s.shape[1] - 1)(t), s
        )
        return y, j


def boundary(parts):
    groups = defaultdict(list)
    for elem in parts:
        for c in elem.edges:
            groups[tuple(sorted((tuple(c[0]), tuple(c[-1]))))].append(c)
    result = {}
    for key, edges in groups.items():
        if len(edges) == 1:
            result[key] = edges[0]
        elif len(edges) != 2 or not np.array_equal(*align(edges[0], edges[1][::-1])):
            raise ValueError("incompatible internal edge")
    return result


def compare_boundary(base, panels):
    test = boundary(panels)
    if set(test) != set(base) or any(
        not np.array_equal(*align(test[k], base[k])) for k in base
    ):
        raise ValueError("changed outer edge")


def area(edges):
    # Green integral around the positively oriented footprint, exact.
    return sum(
        sum(mul(e[:, 0], derivative(e[:, 1]))) / (2 * len(e) - 2)
        for e in edges.values()
    )


def bridge(arcs, breaks, advance):
    if len(arcs) != 4 or len(advance) != len(breaks) - 3 or not set(advance) <= {1, 2}:
        raise ValueError("incompatible turn topology")
    if any(not np.array_equal(a[-1], b[0]) for a, b in zip(arcs, arcs[1:])):
        raise ValueError("broken arc chain")
    start, end = arcs[0][0], arcs[-1][-1]
    chord = [(1 - s) * start + s * end for s in breaks]
    j = 1
    turn = []
    for i, c in enumerate(arcs):
        if i in advance:
            turn.append(Panel(c, np.stack(chord[j : j + 2]), True))
            j += 1
        else:
            turn.append(Panel(c, chord[j], True))
    return turn


class Floor:
    def __init__(self, src, archive=False):
        self.stock = src
        self.caps = []
        self.middle = []
        self.original = []
        expected = {}
        self.levels = None
        self.breaks = None
        for i, (_, _, ys, zs) in enumerate(sections(src)):
            fill = [(k, z) for k, z in enumerate(zs) if z.zone == "plug"]
            if not fill:
                continue
            rear = [(j, y) for j, y in enumerate(ys) if y.zone in ("rear", "rim1")]
            levels = [src.floor]
            for j, y in rear:
                if (
                    y.cap
                    or not np.all(y.p[:, 0, 1] == levels[-1])
                    or not np.all(y.p[:, 1, 1] == y.p[0, 1, 1])
                ):
                    raise ValueError("not a straight plug")
                levels.append(y.p[0, 1, 1])
                if archive:
                    for k, z in fill:
                        net = pair_cell(y, z, False, True, {})[0]
                        key = ("grid", i, j, k)
                        expected[key] = block(key, net, {}).net
            if (
                levels[-1] != src.bounds[3]
                or min(np.diff(levels)) <= 0
                or self.levels not in (None, levels)
            ):
                raise ValueError("nonstationary sweep layers")
            self.levels = levels
            self.add([z for _, z in fill])
        if len(self.caps) != 2 or not self.middle:
            raise ValueError("require a regular band and two end fans")
        self.outer = boundary(self.original)
        self.lengths = np.diff(self.levels)
        if archive:
            for item, _ in cells(
                DATA / "after.jsonl.gz",
                "a28ec0f337f32592f09862934e68c6a9da48777cf3692d910dcff208439dcbe8",
            ):
                if item.key in expected:
                    if not np.array_equal(*[expected.pop(item.key), item.net]):
                        raise ValueError(("original control mismatch", item.key))
                    if ("floor" in item.boundary.values()) != (
                        item.net[..., 1].min() == src.floor
                    ):
                        raise ValueError("missing floor provenance")
                elif "floor" in item.boundary.values():
                    raise ValueError("omitted floor cell")
            if expected:
                raise ValueError("missing original cells")

    def add(self, tiles):
        self.original.extend(Panel(t.p[:, 0], t.p[:, 1], t.cap) for t in tiles)
        if all(t.cap for t in tiles):
            if len(tiles) != 6:
                raise ValueError("unrecognized plug cap")
            self.caps.append([t.p[:, 1] for t in tiles[:4]])
        else:
            lo = tiles[0].p[:, 0]
            hi = tiles[-1].p[:, 1]
            r = [Q(0)]
            for t in tiles:
                h = t.p[:, 1]
                d = hi - lo
                r.append((h[0, 1] - lo[0, 1]) / d[0, 1])
                if not np.array_equal(h, lo + r[-1] * d):
                    raise ValueError("nonruled lanes")
            if self.breaks not in (None, r):
                raise ValueError("lane schedule")
            self.breaks = r
            self.middle.append((lo, hi))

    def choices(self, key):
        s = (
            self.breaks
            if key == "A"
            else linear(Q(0), Q(1), {"E": 4, "B": 2, "C": 3}[key])
        )
        band = []
        for lo, hi in self.middle:
            p = [(1 - t) * lo + t * hi for t in s]
            band.extend(Panel(a, b, False) for a, b in zip(p, p[1:]))
        from itertools import combinations

        options = [
            [bridge(arcs, s, c) for c in combinations((1, 2), len(s) - 3)]
            for arcs in self.caps
        ]
        return band, options
