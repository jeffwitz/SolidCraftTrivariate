"""Offline crossed sketch preparation. No surface or parent data inputs."""

from dataclasses import dataclass
from functools import cached_property
import json
from zipfile import ZipFile
import numpy as np
from src.exact.bernstein import (
    Q,
    interpolation,
    derivative,
    restrict,
    elevate,
    compose,
    positive,
    value,
)
from bevel import compatible, normal, metric


def require(ok, what):
    if not ok:
        raise ValueError(what)


def curve_nets(sketch):
    curves = []
    for e in sketch["nurbs_entities"]:
        require(
            e["degree"] == 3
            and e["knots"] == [0] * 4 + [1] * 4
            and len({w for x, y, w in e["controls"]}) == 1,
            "not a polynomial cubic",
        )
        curves.append(
            (e["id"], np.array([[Q(x, w), Q(y, w)] for x, y, w in e["controls"]]))
        )
    require(len({i for i, c in curves}) == len(curves), "duplicate rail")
    return curves


def read_number(x):
    return Q(x["numerator"]) / Q(x["denominator"])


@dataclass(frozen=True)
class Input:
    bounds: tuple
    floor: Q
    radius: Q
    depth: Q
    curves: tuple
    lineage: tuple
    guide: Q | None = None

    @property
    def layout_radius(self):
        return self.radius if self.guide is None else self.guide

    def moved(self, scale):
        return Input(
            tuple(x * scale for x in self.bounds),
            self.floor * scale,
            self.radius * scale,
            self.depth * scale,
            tuple([(k, c * scale) for k, c in loop] for loop in self.curves),
            self.lineage,
            None if self.guide is None else self.guide * scale,
        )


def read(path):
    with ZipFile(path) as z:
        return from_feature(json.loads(z.read("feature.json")))


def from_feature(x):
    """Read both sketch operands and all operations from a replayed revision."""
    b = x["section"]["base"]
    cut, fillet, bevel = x["edits"]
    (through,) = b["operations"]
    edges = b["outer"]["nurbs_entities"]
    xy = []
    for i, e in enumerate(edges):
        (u, v, w), (a, c, d) = e["controls"]
        s, t, m = edges[(i + 1) % len(edges)]["controls"][0]
        require(
            e["degree"] == 1 and (a * m, c * m) == (s * d, t * d), "broken rectangle"
        )
        xy.append((Q(u, w), Q(v, w)))
    (x0, y0), (x1, v), (u, y1), (a, c) = xy
    require(x0 == a < x1 == u and y0 == v < y1 == c, "unsupported stock orientation")
    h = Q(b["height_mm"])
    req = cut["request"]
    p = req["profile"]
    frame = req["frame"]
    require(
        cut["kind"] == "transverse_profile_cut"
        and req["direction"] == "into_material"
        and through["operation"] == "remove"
        and through["z_interval_mm"] == [0, h],
        "unexpected sweep",
    )
    require(
        [
            list(map(read_number, frame[k]))
            for k in ["normal", "x_axis", "y_axis", "origin"]
        ]
        == [[0, -1, 0], [1, 0, 0], [0, 0, 1], [0, y0, 0]],
        "unsupported cut frame",
    )
    require(
        json.loads(req["entry_face_identity"])
        == [b["base_operation_id"], "lateral", edges[0]["id"]],
        "missing entry lineage",
    )
    for edit, kind, wall in [
        (fillet, "fillet", "outer/" + b["outer"]["id"]),
        (bevel, "chamfer", "feature/" + p["id"] + "/wall"),
    ]:
        require(
            edit["kind"] == "cap_treatment"
            and edit["cap"] == "end"
            and edit["operation"]["kind"] == kind
            and edit["wall_feature"] == wall,
            "unsupported treatment",
        )
    d = bevel["operation"]
    require(d["setback_first_mm"] == d["setback_second_mm"], "unequal bevel")
    return Input(
        (x0, x1, y0, y1, h),
        y0 + read_number(req["depth"]),
        Q(*fillet["operation"]["radius_mm"]),
        Q(*d["setback_first_mm"]),
        (curve_nets(through), curve_nets(p)),
        (
            b["base_operation_id"],
            tuple(e["id"] for e in edges),
            through["operation_id"],
            p["id"],
        ),
    )


def snap(v, bits=40):
    return Q(round(v * (1 << bits)), 1 << bits)


@dataclass(eq=False)
class Rail:
    name: str
    c: np.ndarray
    joins: tuple

    @cached_property
    def d(self):
        return derivative(self.c)

    def n(self, t):
        return self.joins[int(t)] if t in (0, 1) else normal(value(self.d, t))

    def root(self, x, lo, hi):
        a = self.c[:, 0]
        u, v = value(a, lo), value(a, hi)
        if x == u:
            return lo
        if x == v:
            return hi
        require(min(u, v) < x < max(u, v), "outside branch")
        for _ in range(52):
            m = (lo + hi) / 2
            if (value(a, m) < x) == (u < v):
                lo = m
            else:
                hi = m
        return snap((lo + hi) / 2, 48)


@dataclass
class Graph:
    name: str
    interval: tuple
    heights: np.ndarray
    shift: np.ndarray | None


@dataclass
class Trace:
    rail: Rail
    start: Q
    end: Q

    def row(self):
        return restrict(self.rail.c, self.start, self.end)

    def fit(self, a, b, d, eps, degree=8):
        rail = self.rail
        t = [
            rail.root(a + (b - a) * Q(i, degree), self.start, self.end)
            for i in range(degree + 1)
        ]
        c = restrict(rail.c, t[0], t[-1])
        x = c[:, 0].copy()
        require((np.diff(x) > 0).all(), "non-monotone branch")
        x[0], x[-1] = a, b
        require(max(abs(x - c[:, 0])) <= eps / 16, "endpoint snap")
        xi = (x - a) / (b - a)
        h = interpolation(degree) @ np.array([value(rail.c[:, 1], s) for s in t])
        h[0], h[-1] = c[0, 1], c[-1, 1]
        err = compose(h, xi) - elevate(c[:, 1], 3 * degree)
        require(positive(eps - err, 10) and positive(eps + err, 10), "graph budget")
        w = None
        if d:
            w = d * (interpolation(degree) @ np.stack([rail.n(s) for s in t]))
            tangent = derivative(c) * (1 if t[0] < t[-1] else -1)
            require(metric(tangent, compose(w, xi), d, eps), "normal budget")
        return Graph(rail.name, (t[0], t[-1]), h, w)


class Profile:
    def __init__(self, src, d, eps):
        self.d = d
        self.eps = eps
        self.rails = []
        joins = [compatible(src[i - 1][1], c) for i, (name, c) in enumerate(src)]
        for i, (name, c) in enumerate(src):
            self.rails.append(Rail(name, c, (joins[i], joins[(i + 1) % len(src)])))
        # Admit two separate turns interior to entities straddling a seam.
        self.ends = {}
        self.lines = [[], []]
        for i, r in enumerate(self.rails):
            dx = r.d[:, 0]
            orient = 1 if dx[-1] > 0 else -1
            require(dx[0] * dx[-1] != 0, "tangent endpoint")
            stations = [Q(0), Q(1)]
            if dx[0] * dx[-1] < 0:
                lo, hi = Q(0), Q(1)
                for _ in range(46):
                    m = (lo + hi) / 2
                    if value(dx, m) * orient > 0:
                        hi = m
                    else:
                        lo = m
                stations.insert(1, hi)
                self.ends[-orient] = (i, hi, value(r.c[:, 0], hi))
            elif not positive(dx * orient, 8):
                raise ValueError("extra turn")
            for a, b in zip(stations, stations[1:]):
                order = int(value(dx, (a + b) / 2) > 0)
                self.lines[order].append(Trace(r, a, b))
        require(len(self.ends) == 2, "single-lobed projections only")

    def branches(self, a, b):
        def line(traces):
            for t in traces:
                x = t.row()[:, 0]
                if min(x[0], x[-1]) <= a < b <= max(x[0], x[-1]):
                    return t
            raise ValueError("graph interval straddles a source join")

        return tuple(line(group) for group in self.lines)

    def graphs(self, a, b):
        rows = [t.fit(a, b, self.d, self.eps) for t in self.branches(a, b)]
        require(positive(rows[1].heights - rows[0].heights, 8), "profile order")
        return rows

    def turn(self, sign, cut):
        # Clockwise curves. At a left turn walk from low to high; at
        # a right turn traverse the reverse order, also from low to high.
        left, right = self.branches(cut - self.eps, cut + self.eps)

        def foot(t):
            return t.rail.root(cut, t.start, t.end)

        lo, hi = foot(left), foot(right)
        require(left.rail != right.rail, "need a source join inside the cap")
        k = self.rails.index(left.rail)
        require(
            self.rails[(k - sign) % len(self.rails)] == right.rail, "multiple cap joins"
        )
        return Trace(left.rail, lo, Q(sign < 0)), Trace(right.rail, Q(sign > 0), hi)
