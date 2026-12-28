"""Rectangular analysis leaves on regular bilinear spans, in exact coordinates."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import numpy as np

from cycle_grid import grids, contacts, propagate
from trace import Plane, Edge, pairs, basis1
from parts import part

UNIT = (F(0), F(1))


def patch(tile, u, v):
    if tile["d"] != [1, 1, 1]:
        raise ValueError("only bilinear extrusion spans")
    net = np.asarray(tile["net"], dtype=object).reshape(2, 2, 3)
    if len(set(net[:, :, 2].flat)) != 1 or net[0, 0, 2] <= 0:
        raise ValueError("affine edge parameters required")
    # The bilinear Jacobian determinant is affine on the parent square.
    for i, j in product((0, 1), repeat=2):
        x, y, _ = net[1, j] - net[0, j]
        r, s, _ = net[i, 1] - net[i, 0]
        if x * s - y * r <= 0:
            raise ValueError("nonpositive bilinear orientation")
    # Bilinear Bernstein coefficients are the four corner values.
    a, b = basis1(1, np.asarray(u, object)), basis1(1, np.asarray(v, object))
    xyw = np.stack([a @ net[:, :, i] @ b.T for i in range(3)], axis=-1)
    return dict(id=tile["id"], d=tile["d"], net=xyw.reshape(4, 3).tolist())


def edge_list(nets):
    edges = []
    for tile in nets:
        net = np.reshape(np.asarray(tile["net"], object), (2, 2, 3))
        for axis, end in product((0, 1), (0, -1)):
            edges.append(Edge(net.take(end, axis=axis), [0, 1, 2], len(edges)))
    return edges


def nets(tiles, leaves):
    return [patch(tiles[i], u, v) for i, u, v in leaves]


def intervals(values):
    seq = sorted(values)
    return list(zip(seq, seq[1:]))


def check_cover(leaves, count):
    """Sweep every parameter slab. A hole and an overlap cannot cancel."""
    events = [defaultdict(list) for _ in range(count)]
    for i, (lft, rgt), v in leaves:
        if not (0 <= i < count and 0 <= lft < rgt <= 1 and 0 <= v[0] < v[1] <= 1):
            raise ValueError("invalid box")
        events[i][lft].append((1, v))
        events[i][rgt].append((-1, v))
    for group in events:
        xs = sorted(group)
        if not xs or (xs[0], xs[-1]) != UNIT:
            raise ValueError("incomplete span")
        active = set()
        for x in xs:
            for delta, iv in sorted(group[x]):
                if delta < 0:
                    active.remove(iv)
                elif iv in active:
                    raise ValueError("duplicate interval")
                else:
                    active.add(iv)
            if x != 1:
                last = 0
                for a, b in sorted(active):
                    if a != last:
                        raise ValueError("gap or overlap")
                    last = b
                if last != 1:
                    raise ValueError("missing strip")


def check_final(plane, base):
    # The original exterior is a union of whole straight edges. Every
    # free subedge must cover that exterior exactly once in both directions.
    original = base.boundary
    free = plane.boundary
    n = len(original)
    ids = {id(e): j for j, e in enumerate(original + free)}
    cover = [[] for _ in ids]
    for a, b, ia, ib in pairs(original + free):
        i, j = ids[id(a)], ids[id(b)]
        if (i < n) == (j < n):
            raise ValueError("overlapping exterior")
        cover[i].append(sorted(ia))
        cover[j].append(sorted(ib))
    for group in cover:
        prev = 0
        for lo, hi in sorted(group):
            if lo != prev:
                raise ValueError("exterior mismatch")
            prev = hi
        if prev != 1:
            raise ValueError("unpaired internal edge")
    for _, _, u, v in pairs(plane.edges):
        if abs(u[1] - u[0]) != 1 and abs(v[1] - v[0]) != 1:
            raise ValueError("crossing remains")


def mark_points(d):
    corners = {}
    for loop in d["loops"][1:]:
        for a, b in zip(loop, loop[1:] + loop[:1]):
            size = np.linalg.norm(np.subtract(a, b))
            if 2 * size <= d["H"]:
                for pt in (a, b):
                    corners[tuple(pt)] = max(size, corners.get(tuple(pt), 0))
    return corners


def size_ratios(tile, near, minimum):
    net = np.array(tile["net"], float)[[0, 2, 3, 1]]
    xy = net[:, :2] / net[:, 2:]
    sides = np.roll(xy, -1, axis=0) - xy
    side2 = (sides * sides).sum(axis=1)
    if np.any(side2 <= 0):
        raise ValueError("collapsed side")
    rel = near[:, :2, None] - xy.T
    rel = rel.transpose(0, 2, 1)
    projection = np.clip((rel * sides).sum(axis=-1) / side2, 0, 1)
    lengths = np.linalg.norm(rel - projection[:, :, None] * sides, axis=-1)
    dist = lengths.min(axis=1)
    inside = (sides[:, 0] * rel[:, :, 1] >= sides[:, 1] * rel[:, :, 0]).all(axis=1)
    dist[inside] = 0
    selected = dist[dist < near[:, 2] - 1e-9]
    if not len(selected):
        return np.ones(2)
    limit = max(minimum, min(selected) / 2)
    return np.sqrt(side2).reshape(2, 2).mean(axis=0) / limit


def split_directions(tile, near, minimum):
    return tuple(size_ratios(tile, near, minimum) > 1)


def marked(tiles, start, points, minimum, cap=200000):
    if not points:
        return sorted(start)
    if minimum <= 0:
        raise ValueError("positive minimum required")
    near = np.array([[*p, r] for p, r in points.items()], float)
    stack = list(start)
    out = []
    while stack:
        i, u, v = stack.pop()
        flags = split_directions(patch(tiles[i], u, v), near, minimum)
        if any(flags):
            boxes = [
                intervals((a, (a + b) / 2, b)) if split else [(a, b)]
                for (a, b), split in zip([u, v], flags)
            ]
            stack.extend((i, s, t) for s, t in product(*boxes))
            if len(stack) + len(out) > cap:
                raise ValueError("marking budget exceeded")
        else:
            out.append((i, u, v))
    return sorted(out)


def setup(k, h, mode="transfer"):
    tiles = json.loads(Path(k + ".tiles.json").read_text())[0]
    base = Plane(tiles, 1)
    grid = grids(k, base, 6, mode == "transfer")
    start = [
        (i, u, v)
        for i, (a, b) in enumerate(grid)
        for u, v in product(intervals(a), intervals(b))
    ]
    leaves = marked(tiles, start, mark_points(part(k)), h)
    check_cover(leaves, len(tiles))
    return tiles, base, start, leaves


def tensor_count(base, leaves):
    links, partial = contacts(base)
    seeds = [((i, j), t) for i, *box in leaves for j in (0, 1) for t in box[j]]
    grid = propagate(links, seeds)
    extra = [
        (child, u + (t - a) * (v - u) / (b - a))
        for master, child, (a, b), (u, v) in partial
        for t in grid[master]
        if min(a, b) < t < max(a, b)
    ]
    for key, cuts in propagate(links, extra).items():
        grid[key].update(cuts)
    return sum(
        (len(grid[i, 0]) - 1) * (len(grid[i, 1]) - 1) for i in range(len(base.tiles))
    )
