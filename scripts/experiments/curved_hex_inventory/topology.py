"""Incidence ledger using exact parent rectangles and declared links only."""

from collections import defaultdict, Counter
from fractions import Fraction as Q
from itertools import product
import numpy as np
from native_analysis.traction_jump import face_pairs


def box(raw):
    return tuple(tuple(Q(*x) for x in pair) for pair in raw)


def faces(body, cells):
    pending = {}
    links = []
    for i, c in enumerate(cells):
        d = c["domain"]
        for k, t in product(range(3), range(2)):
            key = c["native_parent_id"], k, d[k][t], d[:k] + d[k + 1 :]
            side = (i, k, t)
            if key not in pending:
                pending[key] = side
            else:
                other = pending.pop(key)
                if other[2] == t:
                    raise ValueError("repeated side")
                links.append((other, side, False))
    outer = defaultdict(list)
    for (p, k, _, rect), f in pending.items():
        outer[p, k, bool(f[2])].append((rect, f))
    used = set()

    def consume(spec):
        region = box(spec["domain"])
        result = {}
        for rect, f in outer[spec["parent"], spec["axis"], spec["upper"]]:
            if all(a <= left < r <= b for (a, b), (left, r) in zip(region, rect)):
                key = tuple(
                    ((left - a) / (b - a), (r - a) / (b - a))
                    for (a, b), (left, r) in zip(region, rect)
                )
                if f in used or key in result:
                    raise ValueError("double use")
                used.add(f)
                result[key] = f
        if not result or sum((b - a) * (d - c) for ((a, b), (c, d)) in result) != 1:
            raise ValueError("missing rectangle")
        return result

    for link in body["interfaces"]:
        left, right = consume(link["first"]), consume(link["second"])
        o = link["orientation"]
        for rect, f in left.items():
            target = tuple(
                (1 - b, 1 - a) if flip else (a, b)
                for (a, b), flip in zip(rect, [o["flip_first"], o["flip_second"]])
            )
            links.append(
                (f, right.pop(target[::-1] if o["swap"] else target), o["swap"])
            )
        if right:
            raise ValueError("partial interface")
    boundary = []
    for i, spec in enumerate(body["boundary_regions"]):
        boundary.extend(
            (f, i, spec["feature"]) for f in consume(spec["region"]).values()
        )
    if len(used) != len(pending) or 2 * len(links) + len(boundary) != 6 * len(cells):
        raise ValueError("incidence mismatch")
    numeric = [
        dict(
            native_parent_id=c["native_parent_id"],
            domain=np.array(c["domain"], float).tolist(),
        )
        for c in cells
    ]
    check = {(a, b, o.get("swap", False)) for a, b, o, _ in face_pairs(body, numeric)}
    if check != set(links):
        raise ValueError("independent trace mismatch")
    return links, boundary


def components(indices, links):
    graph = defaultdict(set)
    unseen = set(indices)
    for (i, *_), (j, *_), _ in links:
        graph[i].add(j)
        graph[j].add(i)
    groups = []
    while unseen:
        stack = [min(unseen)]
        members = set()
        while stack:
            i = stack.pop()
            if i in unseen:
                unseen.remove(i)
                members.add(i)
                stack.extend(graph[i] & unseen)
        groups.append(sorted(members))
    return sorted(groups, key=len, reverse=True)


def compare(records, links):
    def counts(face):
        i, k, _ = face
        n = records[i].get("n")
        return n and n[:k] + n[k + 1 :]

    states = []
    for a, b, swap in links:
        x, y = counts(a), counts(b)
        if not x or not y:
            states.append("neither" if not x and not y else "one")
        else:
            states.append("match" if x == (y[::-1] if swap else y) else "conflict")
    return states, dict(Counter(states))
