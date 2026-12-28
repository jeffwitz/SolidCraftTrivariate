"""Grading for the offline shoulder comparison. Keep split masters nested."""

import json
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from parts import part
from trace import Plane, pairs


def axis(e):
    return e.index // 4, 1 - e.index % 4 // 2


def grading(k, plane, n):
    d = part(k)

    def rim(p):
        return (p[0] - d["x"]) ** 2 + (p[1] - d["y"]) ** 2 == d["r"] ** 2

    links = defaultdict(list)
    split = set()
    seeds = []
    for e in plane.edges:
        if rim(e.p) != rim(e.q):
            seeds.append((axis(e), rim(e.q)))
    for a, b, ia, ib in pairs(plane.edges):
        if abs(ia[1] - ia[0]) == abs(ib[1] - ib[0]) == 1:
            flip = (ia[1] < ia[0]) != (ib[1] < ib[0])
            links[axis(a)].append((axis(b), flip))
            links[axis(b)].append((axis(a), flip))
        else:
            for e, iv in [(a, ia), (b, ib)]:
                if abs(iv[1] - iv[0]) != 1:
                    assert abs(iv[1] - iv[0]) == F(1, 2) and n % 2 == 0
                    split.add(axis(e))

    ends = defaultdict(set)
    while seeds:
        key, high = seeds.pop()
        if high not in ends[key]:
            ends[key].add(high)
            seeds.extend((other, high != rev) for other, rev in links[key])

    def grid(key):
        g = [F(i, n) for i in range(n + 1)]
        if len(ends[key]) != 1:
            return g
        span = F(1, 2) if key in split else F(1)
        g = [s * s / span if s < span else s for s in g]
        return [1 - x for x in reversed(g)] if True in ends[key] else g

    return [[grid((i, j)) for j in range(2)] for i in range(len(plane.tiles))]


def planes(k, route, n, radial):
    groups = json.loads(Path(f"{k}.{route}.json").read_text())
    tiles = sum(groups, [])
    grid = grading(k, Plane(tiles, 1), n) if radial else None
    p = Plane(tiles, n, grid)
    q = Plane(groups[1], n, p.grids[len(groups[0]) :])
    return p, q


if __name__ == "__main__":
    import sys

    for route, ns in [("tiles", [2, 4]), ("matched", [2, 3])]:
        for n in ns:
            for radial in [False, True]:
                p, q = planes(sys.argv[1], route, n, radial)
                print(route, n, radial, len(p.free), len(q.free), p.stats, flush=True)
