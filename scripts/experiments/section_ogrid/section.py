"""Extract polynomial planar annuli, keeping exact native inner splines."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path
import json
import numpy as np
from inventory import load
from edge_offset_oracle import elevate_homogeneous


def elevate(c, d):
    return [p[:2] for p in elevate_homogeneous([[x, y, 0, 1] for x, y in c], d)]


def plane(name):
    root = (
        Path(__file__).resolve().parents[3]
        / "docs/results/curved-hex-inventory/feature"
    )
    cells = list(map(load, Path("feature.tsv").read_text().splitlines()))
    axis, upper = {"bottom": (2, False), "top": (2, True), "front": (1, False)}[name]
    body = json.loads(Path("feature.json").read_text())["body"]
    level = (max if upper else min)(
        Q(p[axis], p[3]) for parent in body["parents"] for p in parent["controls"]
    )
    patches = []
    for (i, k, s), _, _ in map(
        json.loads, (root / "boundary.jsonl").read_text().splitlines()
    ):
        c = cells[i]
        if c["domain"] != c["source"]:
            raise ValueError("wider source")
        net = (
            np.array(c["net"], object)
            .reshape(*(v + 1 for v in c["degrees"]), 4)
            .take(-s, axis=k)
        )
        if not np.all(net[:, :, axis] == level * net[:, :, 3]):
            continue
        if np.ptp(net[:, :, 3]) != 0:
            raise ValueError("non-polynomial")
        xy = np.delete(net[:, :, :3], axis, axis=2) * Q(1, net[0, 0, 3])
        # Orient relative to the global 2D coordinate plane.
        positive = (k % 2 == 0) == bool(s)
        if axis == 1:
            positive = not positive
        if not upper:
            positive = not positive
        patches.append(xy if positive else xy[::-1])
    if not patches:
        raise ValueError("empty plane")
    return patches


def edges(patches):
    incidence = defaultdict(list)
    valence = Counter()
    for net in patches:
        for c in (net[:, 0], net[-1], net[::-1, -1], net[0, ::-1]):
            a, b = tuple(c[0]), tuple(c[-1])
            valence[a] += 1
            if a == b:
                raise ValueError("collapsed edge")
            incidence[tuple(sorted((a, b)))].append(c)
    outer = []
    for pair in incidence.values():
        if len(pair) == 1:
            outer.append(pair[0])
            continue
        if len(pair) != 2:
            raise ValueError("nonmanifold")
        a, b = pair
        d = max(len(a), len(b)) - 1
        if elevate(a, d) != elevate(b[::-1], d):
            raise ValueError("mismatched controls")
    points = np.vstack(outer)
    lo = points.min(0)
    hi = points.max(0)
    rim = []
    length = Q(0)
    for c in outer:
        if not ((c == lo).all(0) | (c == hi).all(0)).any():
            rim.append(c[::-1])
            continue
        delta = c[-1] - c[0]
        if np.any(np.diff(c, axis=0) @ delta < 0):
            raise ValueError("reversed outer trace")
        length += sum(abs(delta))
    if length != 2 * sum(hi - lo):
        raise ValueError("outer length")
    lookup = {tuple(c[0]): c for c in rim}
    if len(lookup) != len(rim):
        raise ValueError("branch")
    arcs = []
    v = min(lookup)
    while lookup:
        c = lookup.pop(v)
        arcs.append(c)
        v = tuple(c[-1])
    if v != tuple(arcs[0][0]):
        raise ValueError("open")
    boundary = {tuple(c[0]) for c in outer}
    counts = dict(
        interior_extraordinary=sum(
            n != 4 and p not in boundary for p, n in valence.items()
        ),
        boundary=len(boundary),
        corners=4,
        other_boundary=len(boundary) - 4,
    )
    return arcs, lo, hi, counts
