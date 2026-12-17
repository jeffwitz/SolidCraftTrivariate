"""Lossless regrouping of rectangles in an already certified material sweep.

Use the same parameter and exact Bernstein ordinates throughout a slab.
The resulting cover belongs to integration only. No parent, interface or
load identity is changed. The private Rust stream is single-material.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import pairwise
import numpy as np


def lower(a, b):
    # Sufficient order on the open interval, including a taper at either end.
    return a != b and all(x <= y for x, y in zip(a, b, strict=True))


def runs(intervals):
    """Join chains only at identical endpoint graphs. Leave any gap intact."""
    chains = []
    for a, b in sorted(intervals):
        if chains and chains[-1][1] == a:
            chains[-1] = (chains[-1][0], b)
        else:
            chains.append((a, b))
    return chains


def whole_sides(boxes):
    groups = defaultdict(list)
    for a, b, c, d in boxes:
        groups[c, d].append((a, b))
    return [(a, b, c, d) for (c, d), spans in groups.items() for a, b in runs(spans)]


def transpose(boxes):
    return [(c, d, a, b) for a, b, c, d in boxes]


def bands(boxes):
    """Try a different rectangular cover through T junctions, without a mesh.

    Only make temporary bands when the distinct breaks are ordered by
    their entire control rows. Collect intervals on each band, then reunite
    consecutive bands with identical spans. No cancellation by area.
    """
    starts, ends = defaultdict(list), defaultdict(list)
    for a, b, c, d in boxes:
        starts[a].append((c, d))
        ends[b].append((c, d))
    cuts = sorted(starts.keys() | ends.keys())
    if not all(lower(a, b) for a, b in pairwise(cuts)):
        return boxes
    active, grouped = set(), defaultdict(list)
    for a, b in pairwise(cuts):
        for span in ends[a]:
            active.remove(span)
        for span in starts[a]:
            if span in active:
                raise ValueError("overlapping section interiors")
            active.add(span)
        for span in runs(active):
            grouped[span].append((a, b))
    return [(a, b, c, d) for (c, d), spans in grouped.items() for a, b in runs(spans)]


def partition(boxes):
    if len(boxes) < 2:
        return boxes
    # Prefer retaining the original cover on a tie. Fall back to whole
    # sides when graph order is undecided. Bound temporary band work.
    options = [boxes]
    for reverse in [False, True]:
        current = transpose(boxes) if reverse else boxes
        while True:
            merged = transpose(whole_sides(transpose(whole_sides(current))))
            if len(merged) == len(current):
                break
            current = merged
        options.append(transpose(current) if reverse else current)
        if len(current) <= 256 and len(current) > 2:
            striped = bands(current)
            options.append(transpose(striped) if reverse else striped)
    best = min(options, key=len)
    return sorted(best)


def group(rows, tags, angular):
    slabs = defaultdict(list)
    for raw, tag in zip(rows, tags, strict=True):
        if not all(isinstance(v, (int, Fraction)) for v in raw.flat):
            raise ValueError("exact section coefficients required")
        if angular:
            # Interpolate each moving side in 1 - cos(theta).
            x = tuple(raw[:2])
            a, b, u, v, c, d, w, z = raw[2:]
            box = ((a, u), (b, v), (c, w), (d, z))
        else:
            x, *box = map(tuple, raw)
        a, b, c, d = box
        if not lower(a, b) or not lower(c, d):
            raise ValueError("unproved section order")
        slabs[tag, x].append(box)
    out, labels = [], []
    for (tag, x), boxes in slabs.items():
        for a, b, c, d in partition(boxes):
            if angular:
                row = (*x, a[0], b[0], a[1], b[1], c[0], d[0], c[1], d[1])
            else:
                row = (x, a, b, c, d)
            out.append(np.asarray(row, object))
            labels.append(tag)
    return out, labels


def compact(model):
    """Pure integration view. Tags separate traces such as distinct materials."""
    result = model.copy()
    for name in ("sections", "caps"):
        rows = model[name]
        key = name + "_tags"
        tags = model.get(key, [None] * len(rows))
        result[name], result[key] = group(rows, tags, name == "caps")
    return result
