"""One partial transfer on a fixed extruded section. No geometry edits."""

from collections import defaultdict
from fractions import Fraction as F
import json
from pathlib import Path
from parts import part
from shoulder_grid import axis
from trace import Plane, pairs


def propagate(links, seeds):
    seen = defaultdict(set)
    while seeds:
        key, t = seeds.pop()
        if t in seen[key]:
            continue
        seen[key].add(t)
        seeds.extend((other, 1 - t if flip else t) for other, flip in links[key])
    return seen


def contacts(base):
    links = defaultdict(list)
    partial = []
    for a, b, ia, ib in pairs(base.edges):
        if abs(ia[1] - ia[0]) == abs(ib[1] - ib[0]) == 1:
            flip = (ia[1] < ia[0]) != (ib[1] < ib[0])
            links[axis(a)].append((axis(b), flip))
            links[axis(b)].append((axis(a), flip))
        else:
            if abs(ia[1] - ia[0]) == 1:
                a, b, ia, ib = b, a, ib, ia
            assert abs(ib[1] - ib[0]) == 1
            partial.append((axis(a), axis(b), ia, ib))
    return links, partial


def refine_short(d, base, links, grid):
    def length2(a, b):
        return sum((x - y) ** 2 for x, y in zip(a, b))

    radius2 = defaultdict(int)
    for loop in d["loops"][1:]:
        for a, b in zip(loop, loop[1:] + loop[:1]):
            size = length2(a, b)
            if 4 * size <= d["H"] ** 2:
                for point in (a, b):
                    radius2[tuple(point)] = max(radius2[tuple(point)], size)
    for _ in range(2):
        seeds = []
        for edge in base.edges:
            key = axis(edge)
            values = sorted(grid[key])
            for point, rev in ((edge.p, False), (edge.q, True)):
                if point not in radius2:
                    continue
                order = values[::-1] if rev else values
                for a, b in zip(order, order[1:]):
                    if length2(point, edge.at(a)) < radius2[point]:
                        seeds.append((key, (a + b) / 2))
        for key, extra in propagate(links, seeds).items():
            grid[key].update(extra)


def grids(k, base, n, transfer, short=False):
    d = part(k)
    links, partial = contacts(base)
    seeds = []
    for e in base.boundary:
        if e.p[0] == e.q[0] == d["L"] or (e.p[1] == e.q[1] and e.p[1] in (0, d["D"])):
            continue
        i, j = axis(e)
        seeds.append(((i, 1 - j), e.index % 2))
    directions = propagate(links, seeds)

    def initial(key):
        g = [F(i, n) for i in range(n + 1)]
        if len(directions[key]) != 1:
            return set(g)
        return {s * s if 0 in directions[key] else 1 - (1 - s) ** 2 for s in g}

    keys = [(i, j) for i in range(len(base.tiles)) for j in (0, 1)]
    grid = {key: initial(key) for key in keys}
    if short:
        refine_short(d, base, links, grid)
    additions = []
    if transfer:
        # Collect once from the original grids, including on cyclic components.
        for master, child, (a, b), (u, v) in partial:
            for t in grid[master]:
                if min(a, b) < t < max(a, b):
                    additions.append((child, u + (t - a) * (v - u) / (b - a)))
        for key, extra in propagate(links, additions).items():
            grid[key].update(extra)
    return [[sorted(grid[i, j]) for j in (0, 1)] for i in range(len(base.tiles))]


def make(k, n, mode):
    tiles = json.loads(Path(k + ".tiles.json").read_text())[0]
    g = (
        None
        if mode == "uniform"
        else grids(
            k, Plane(tiles, 1), n, mode in ("transfer", "short"), mode == "short"
        )
    )
    p = Plane(tiles, n, g)
    p.stats["elements"] = sum((len(a) - 1) * (len(b) - 1) for a, b in p.grids)
    p.stats["min_interval"] = float(
        min(v - u for grid in p.grids for a in grid for u, v in zip(a, a[1:]))
    )
    return p
