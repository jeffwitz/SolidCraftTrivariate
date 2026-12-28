"""One local strip per selected crossing, or finite four-strip completion."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from leaf_geometry import intervals, nets, edge_list
from trace import pairs


def mapped(box, t):
    return box[0] + t * (box[1] - box[0])


def select(contacts):
    selected = {}
    for a, b, u, v in contacts:
        if abs(u[1] - u[0]) == 1 or abs(v[1] - v[0]) == 1:
            continue
        choices = []
        for edge, iv in ((a, u), (b, v)):
            (cut,) = [x for x in iv if 0 < x < 1]
            choices.append((abs(cut - F(1, 2)), edge.index, cut))
        _, index, cut = min(choices)
        selected.setdefault(index // 4, (index % 4, cut))
    return selected


def single(leaf, side, t):
    i, *box = leaf
    normal = side // 2
    a, b = box[normal]
    c, d = box[1 - normal]
    middle = (a + b) / 2
    strip, rest = (a, middle), (middle, b)
    if side % 2:
        strip, rest = rest, strip
    split = mapped((c, d), t)
    return [
        (i, x, y) if normal == 0 else (i, y, x)
        for x, y in [(strip, (c, split)), (strip, (split, d)), (rest, (c, d))]
    ]


def pinwheel(leaf, requests):
    """Side order left, right, bottom, top. All cuts in local [0,1]."""
    i, u, v = leaf
    left, right, bottom, top = requests

    def margins(cuts):
        delta = min([F(1, 3)] + [min(t, 1 - t) / 2 for t in cuts])
        return delta, 1 - delta

    a, b = margins(bottom | top)
    c, d = margins(left | right)
    regions = [
        ({a, b} | bottom | top, {c, d} | left | right),
        ({a, F(1)} | bottom, {F(0), c}),
        ({b, F(1)}, {c, F(1)} | right),
        ({F(0), b} | top, {d, F(1)}),
        ({F(0), a}, {F(0), d} | left),
    ]
    for xs, ys in regions:
        for x, y in product(intervals(xs), intervals(ys)):
            yield i, tuple(mapped(u, t) for t in x), tuple(mapped(v, t) for t in y)


def bounded(leaves, contacts, active, cap):
    # All requests are collected before the first split.
    need = defaultdict(set)
    for a, b, ia, ib in contacts:
        for e, iv, other in ((a, ia, b), (b, ib, a)):
            if e.index // 4 not in active:
                continue
            need[e.index].update(t for t in iv if 0 < t < 1)
            if other.index // 4 in active:
                need[e.index].add(sum(iv) / 2)
    result = []
    for j, leaf in enumerate(leaves):
        if j in active:
            cuts = [need[4 * j + s] for s in range(4)]
            for part in pinwheel(leaf, cuts):
                result.append(part)
                if len(result) > cap:
                    raise ValueError("closure budget exceeded")
        else:
            result.append(leaf)
            if len(result) > cap:
                raise ValueError("closure budget exceeded")
    return result


def close(tiles, marked, method, cap=200000, observe=None):
    if method not in ("strip", "bounded", "hybrid"):
        raise ValueError(method)
    leaves = marked
    passes = 0
    while True:
        if len(leaves) > cap:
            raise ValueError("closure budget exceeded")
        contacts = list(pairs(edge_list(nets(tiles, leaves))))
        chosen = select(contacts)
        if not chosen:
            return leaves, passes
        if observe is not None:
            observe(leaves, chosen)
        if method == "bounded" or (method == "hybrid" and passes):
            return bounded(leaves, contacts, chosen, cap), passes + 1
        if passes >= 59:
            raise ValueError("strip round cap")
        leaves = [
            child
            for j, leaf in enumerate(leaves)
            for child in (single(leaf, *chosen[j]) if j in chosen else [leaf])
        ]
        passes += 1
