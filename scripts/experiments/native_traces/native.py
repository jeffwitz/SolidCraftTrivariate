"""Exact planar restrictions of C0 native extrusion spans. No remeshed CAD."""

from collections import defaultdict, Counter
from fractions import Fraction as F
from itertools import product
from dataclasses import dataclass, field
import numpy as np


def require(test, why):
    if not test:
        raise ValueError(why)


def lag(t):
    return ((1 - t) * (1 - 2 * t), 4 * t * (1 - t), t * (2 * t - 1))


def mix(a, b, t):
    return a + (b - a) * t


def triple(a, b):
    return (a, (a + b) / 2, b)


def pairs(xs):
    return zip(xs, xs[1:])


def point(h):
    x, y, w = h
    require(w > 0, "weight")
    return x / w, y / w


def fractions(q):
    return [F(*t) for t in q]


def axis_data(knots, d, count):
    k = fractions(knots)
    require(
        k == sorted(k)
        and k[0] == 0
        and k[-1] == 1
        and d in (1, 2)
        and len(k) == count + d + 1,
        "unclamped axis",
    )
    require(
        all(v == d + (t in (0, 1)) for t, v in Counter(k).items()),
        "requires C0 extraction",
    )
    return sorted(set(k))


def extrusion(p):
    u, v, z = p["degrees"]
    size = p["shape"]
    axes = [axis_data(t, d, s) for t, d, s in zip(p["knots"], p["degrees"], size)]
    require(z == 1, "axial degree")
    h = np.array(p["controls"], object).reshape(*size, 4)
    height = F(h[0, 0, -1, 2], h[0, 0, -1, 3])
    require(height > 0 and (h[:, :, :, 3] > 0).all(), "positive extrusion")
    for k, t in enumerate(axes[-1]):
        require(
            np.array_equal(
                h[:, :, k, :][:, :, [0, 1, 3]], h[:, :, 0, :][:, :, [0, 1, 3]]
            )
            and np.all(h[:, :, k, 2] == t * height * h[:, :, k, 3]),
            "non-affine extrusion",
        )
    return height, axes[:2], h[:, :, 0, :][:, :, [0, 1, 3]]


@dataclass(eq=False)
class Cell:
    pid: str
    height: F
    box: tuple
    h: np.ndarray
    edges: dict = field(default_factory=dict)
    neighbors: set = field(default_factory=set)

    def __post_init__(self):
        for d, t in product(range(2), repeat=2):
            self.edges[d, t] = Side(self, d, t)

    def key(self, u, v):
        return (self.pid, mix(*self.box[0], u), mix(*self.box[1], v))


class Side:
    def __init__(self, c, d, t):
        self.cell, self.d, self.t = c, d, t
        self.a, self.b = c.box[1 - d]
        self.line = (c.pid, d, c.box[d][t])
        self.net = np.take(c.h, t * 2, axis=d)
        self.segments = []

    def local(self, s):
        return (s - self.a) / (self.b - self.a)

    def key(self, t):
        return self.cell.key(t, self.t) if self.d else self.cell.key(self.t, t)

    def at(self, t):
        return np.array(lag(t), object) @ self.net


def controls(net, box):
    def coeff(n, t):
        return [1 - t, t] if n == 2 else [(1 - t) ** 2, 2 * t * (1 - t), t * t]

    a, b = [
        np.array([coeff(n, t) for t in triple(*ab)], object)
        for ab, n in zip(box, net.shape)
    ]
    return ((a @ net.transpose(2, 0, 1)) @ b.T).transpose(1, 2, 0)


def cells(p, n):
    height, axes, net = extrusion(p)
    u, v, _ = p["degrees"]
    grid = [F(i, n) for i in range(n + 1)]
    for (i, s), (j, t) in product(*[enumerate(pairs(k)) for k in axes]):
        patch = net[i * u : i * u + u + 1, j * v : j * v + v + 1]
        for x, y in product(pairs(grid), repeat=2):
            box = tuple(
                (mix(*st, a), mix(*st, b)) for st, (a, b) in zip((s, t), (x, y))
            )
            yield Cell(p["id"], height, box, controls(patch, [x, y]))


def face(f):
    a = f["axis"]
    require(a in (0, 1), "non-lateral interface")
    return (
        (f["parent"], a, F(f["upper"])),
        fractions(f["domain"][0]),
        fractions(f["domain"][1]),
    )


def build(body, n, perturb):
    plan = [c for p in body["parents"] for c in cells(p, n)]
    heights = {c.pid: c.height for c in plan}
    require(
        len(heights) == len(body["parents"]) and len(set(heights.values())) == 2,
        "two heights",
    )
    change = None
    if perturb:
        for i in body["interfaces"]:
            (key, (a, b), _), (other, _, _) = map(face, [i["first"], i["second"]])
            if heights[key[0]] == heights[other[0]]:
                continue
            edge = next(
                e
                for c in plan
                for e in c.edges.values()
                if e.line == key and e.a < b and e.b > a
            )
            change = edge.cell
            plan.remove(change)
            for box in product(*(pairs(triple(*x)) for x in change.box)):
                local = [
                    tuple((v - a) / (b - a) for v in iv)
                    for (a, b), iv in zip(change.box, box)
                ]
                h = change.h.transpose(2, 0, 1)
                x, y = [np.array([lag(t) for t in triple(*ab)], object) for ab in local]
                plan.append(
                    Cell(
                        change.pid, change.height, box, (x @ h @ y.T).transpose(1, 2, 0)
                    )
                )
            break
        require(change is not None, "no joint")
    return plan, heights, change


def lines(plan):
    sides = defaultdict(list)
    for c in plan:
        for e in c.edges.values():
            sides[e.line].append(e)
    return sides
