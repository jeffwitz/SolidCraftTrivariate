"""Identify common trace nodes by declared incidence only."""

from dataclasses import dataclass
from fractions import Fraction as F
import numpy as np
from native import build, face, lag, lines, mix, pairs, point, require, triple


@dataclass
class Segment:
    a: F
    b: F
    keys: tuple
    w: tuple

    def basis(self, t):
        basis = [v * w for v, w in zip(lag((t - self.a) / (self.b - self.a)), self.w)]
        den = sum(basis)
        require(den > 0, "invalid trace denominator")
        return [v / den for v in basis]


class Nodes:
    def __init__(self):
        self.parent = {}
        self.points = {}

    def add(self, k, h):
        xy = point(h)
        require(self.points.setdefault(k, xy) == xy, "disagreed nodal position")
        self.parent.setdefault(k, k)

    def root(self, k):
        while self.parent[k] != k:
            self.parent[k] = self.parent[self.parent[k]]
            k = self.parent[k]
        return k

    def tie(self, a, b):
        require(self.points[a] == self.points[b], "oriented vertex mismatch")
        x, y = self.root(a), self.root(b)
        self.parent[max(x, y)] = min(x, y)


def piece(nodes, e, a, b, w=None):
    if b < a:
        a, b, w = b, a, w[::-1]
    pts = triple(a, b)
    keys = tuple(e.key(t) for t in pts)
    for k, t in zip(keys, pts):
        nodes.add(k, e.at(t))
    if w is None:
        w = tuple(e.at(t)[2] for t in pts)
    s = Segment(a, b, keys, w)
    e.segments.append(s)
    return s


# Five rational evaluations determine the zero polynomial after cross
# multiplication of two maps with numerators and weights of degree <=2.
def link(nodes, e, f, iv, jv):
    e.cell.neighbors.add((f.cell.pid, f.cell.box))
    f.cell.neighbors.add((e.cell.pid, e.cell.box))
    lhs = piece(nodes, e, *iv)
    rhs = piece(nodes, f, *jv, lhs.w)
    backwards = jv[0] > jv[1]
    order = slice(None, None, -1 if backwards else 1)
    for a, b in zip(lhs.keys, rhs.keys[order]):
        nodes.tie(a, b)
    ratios = set()
    for i in range(5):
        t = F(i, 4)
        u, v = mix(*iv, t), mix(*jv, t)
        p, q = e.at(u), f.at(v)
        require(point(p) == point(q), "noncoincident native maps")
        ratios.add(p[2] / q[2])
        basis = lhs.basis(u)
        require(basis == rhs.basis(v)[order], "basis mismatch")
        require(
            all(
                sum(c * nodes.points[k][j] for c, k in zip(basis, lhs.keys))
                == point(q)[j]
                for j in (0, 1)
            ),
            "lost affine trace",
        )
    return len(ratios) == 1


def ports(edges, iv):
    a, b = iv

    def at(t):
        return (t - a) / (b - a)

    for e in edges:
        x, y = sorted((at(e.a), at(e.b)))
        lo, hi = max(F(0), x), min(F(1), y)
        if lo < hi:
            yield lo, hi, e


def connect(nodes, left, right, a, b):
    require(a[0] < a[1] and b[0] != b[1], "empty interface")
    covers = [list(ports(side, iv)) for side, iv in [(left, a), (right, b)]]
    marks = []
    for group in covers:
        intervals = sorted((x, y) for x, y, _ in group)
        require(
            intervals
            and intervals[0][0] == 0
            and intervals[-1][1] == 1
            and all(x[1] == y[0] for x, y in pairs(intervals)),
            "incomplete port",
        )
        marks.append({x for x, _ in intervals})
    proportional = True
    count = 0
    for x, y, e in covers[0]:
        for u, v, f in covers[1]:
            lo, hi = max(x, u), min(y, v)
            if lo >= hi:
                continue

            def local(edge, interval):
                return tuple(edge.local(mix(*interval, t)) for t in (lo, hi))

            proportional &= link(nodes, e, f, local(e, a), local(f, b))
            count += 1
    # A slave element must not straddle the end of the declared patch.
    complete = [
        all(min(*iv) <= edge.a < edge.b <= max(*iv) for _, _, edge in port)
        for port, iv in zip(covers, (a, b))
    ]
    nested = (marks[0] <= marks[1] and complete[1]) or (
        marks[1] <= marks[0] and complete[0]
    )
    return count, proportional, nested


def match(body, plan, heights, nodes):
    by = lines(plan)
    for (_, _, s), edges in by.items():
        if s not in (0, 1):
            for e in edges:
                if e.t:
                    connect(
                        nodes,
                        [e],
                        [q for q in edges if not q.t],
                        (e.a, e.b),
                        (e.a, e.b),
                    )
    records = []
    for pair in body["interfaces"]:
        k, a, z = face(pair["first"])
        second, b, w = face(pair["second"])
        o = pair["orientation"]
        require(not o["swap"] and not o["flip_second"], "unsupported orientation")
        h, g = heights[k[0]], heights[second[0]]
        require(
            [v * h for v in z] == [v * g for v in w] == [0, min(h, g)], "axial extent"
        )
        if o["flip_first"]:
            b.reverse()
        records.append(connect(nodes, by[k], by[second], a, b))
    # Only faces touching the lower plane count here. A tall column's
    # exposed wall above a partial join keeps the same trace basis.
    for wall in body["boundary_regions"]:
        f = wall["region"]
        if f["axis"] == 2:
            continue
        k, a, z = face(f)
        if z[0] != 0:
            continue
        for lo, hi, e in ports(by[k], a):
            piece(nodes, e, e.local(mix(*a, lo)), e.local(mix(*a, hi)))
    return records


def mark(body, plan, heights):
    from native import children

    match(body, plan, heights, Nodes())
    walls = [
        face(w["region"])
        for w in body["boundary_regions"]
        if w["lineage"]["role"] == "through_wall"
    ]

    def touches(c):
        return any(heights[p] != c.height for p, _ in c.neighbors) or any(
            edge.line == line and edge.a < b and a < edge.b
            for edge in c.edges.values()
            for line, (a, b), _ in walls
        )

    seed = [c for c in plan if touches(c)]
    marked = {(c.pid, c.box) for c in seed}
    for c in seed:
        marked.update(c.neighbors)
    new = []
    for c in plan:
        if (c.pid, c.box) in marked:
            new.extend(children(c))
        else:
            c.neighbors.clear()
            for side in c.edges.values():
                side.segments.clear()
            new.append(c)
    require(len(new) == len(plan) + 3 * len(marked), "refinement count")
    return new, dict(
        initial=len(plan),
        seed=len(seed),
        marked=len(marked),
        proper=len(marked) < len(plan),
    )


def setup(body, n, perturb=False, local=False):
    plan, heights, change = build(body, n, perturb)
    extra = {}
    if local:
        plan, extra = mark(body, plan, heights)
    nodes = Nodes()
    records = match(body, plan, heights, nodes)
    for c in plan:
        nodes.add(c.key(F(1, 2), F(1, 2)), c.h[1, 1])
        for e in c.edges.values():
            e.segments.sort(key=lambda s: s.a)
            require(
                e.segments
                and e.segments[0].a == 0
                and e.segments[-1].b == 1
                and all(x.b == y.a for x, y in pairs(e.segments)),
                "incomplete side partition",
            )
    roots = {k: i for i, k in enumerate(sorted(set(map(nodes.root, nodes.points))))}
    ids = {k: roots[nodes.root(k)] for k in nodes.points}
    require(
        len(set(nodes.points.values())) == len(roots),
        "unjoined junction or repeated nodal position",
    )
    xy = np.array([nodes.points[k] for k in roots], float)
    stats = dict(
        **extra,
        cells=len(plan),
        nodes=len(xy),
        interfaces=len(records),
        pieces=sum(r[0] for r in records),
        gauges=sum(not r[1] for r in records),
        breaks=sum(not r[2] for r in records),
        raw_miss=sum(not (r[1] and r[2]) for r in records),
        enriched=sum(len(e.segments) > 1 for c in plan for e in c.edges.values()),
    )
    return plan, ids, xy, stats, change
