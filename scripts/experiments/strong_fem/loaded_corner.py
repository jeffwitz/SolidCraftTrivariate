"""Second-stage loading on frozen non-dyadic, individually sized grids."""

import json
from fractions import Fraction as F
from itertools import product
from math import ceil
from pathlib import Path
import sys
import numpy as np
from cycle import measure
from independent_layout import verify_body
from leaf_geometry import (
    check_cover,
    check_final,
    intervals,
    mark_points,
    nets,
    patch,
    setup,
    size_ratios,
)
from leaf_closure import close
from parts import part
from stiffness_spectrum import spectrum
from trace import Plane


def equal_parts(box, count):
    a, b = box
    return intervals([a + (b - a) * F(i, count) for i in range(count + 1)])


def local_counts(tiles, start, points, h, cap=200000):
    if h <= 0 or len(start) > cap:
        raise ValueError("invalid sizing or starting budget")
    near = np.array([[*k, v] for k, v in points.items()], float)
    out = []
    for i, u, v in start:
        ratios = size_ratios(patch(tiles[i], u, v), near, h) if points else (1, 1)
        a, b = map(ceil, ratios)
        if min(a, b) < 1 or len(out) + a * b > cap:
            raise ValueError("marking budget exceeded")
        out.extend((i, x, y) for x, y in product(equal_parts(u, a), equal_parts(v, b)))
    return out


def active_sites(tiles, active, height):
    if not active:
        raise ValueError("second stage did not run")
    sites = []
    for net in nets(tiles, active):
        a, b = F(413, 1000), F(587, 1000)
        weights = [(1 - a) * (1 - b), (1 - a) * b, a * (1 - b), a * b]
        x, y, w = np.asarray(weights, object) @ np.asarray(net["net"], object)
        for z in (0.173, 0.827):
            sites.append([float(x / w), float(y / w), z * height])
    return sites


def build(k, h, mode):
    d = part(k)
    t, base, start, recursive = setup(k, h)
    marked = (
        recursive if mode == "recursive" else local_counts(t, start, mark_points(d), h)
    )
    check_cover(marked, len(t))
    sizes = []
    active = []

    def record(leaves, chosen):
        sizes.append(len(leaves))
        if len(sizes) == 2:
            active.extend(leaves[j] for j in sorted(chosen))

    leaves, n = close(
        t, marked, "strip" if mode == "strip" else "hybrid", observe=record
    )
    if mode == "hybrid" and n != 2:
        raise ValueError("missing second-stage test")
    check_cover(leaves, len(t))
    p = Plane(nets(t, leaves), 1)
    check_final(p, base)
    p.stats.update(
        start=len(start),
        marked=len(marked),
        after_strip=(sizes + [len(leaves)] * 2)[1],
        passes=n,
        second_active=len(active),
    )
    tag = f"{mode}-{h}"
    Path(f"{k}-{tag}.leaves").write_text(json.dumps(leaves, default=str))
    if mode == "hybrid" and h == 1:
        points = active_sites(t, active, d["H"])
        path = Path(k + ".active.json")
        if path.exists():
            assert json.loads(path.read_text()) == points
        else:
            path.write_text(json.dumps(points))
        Path(k + ".active.leaves").write_text(json.dumps(active, default=str))
    print(k, tag, p.stats, flush=True)
    return p


def run(k, stage):
    verify_body(k)
    if stage == "prepare":
        build(k, 1, "hybrid")
        return
    if stage != "solve":
        raise ValueError(stage)
    for mode, h in [("hybrid", 2), ("hybrid", 1), ("strip", 1), ("recursive", 1)]:
        p = build(k, h, mode)
        tag = f"{mode}-{h}"
        measure(k, 6, 3, tag, 8, True, p, spectrum)
        if mode == "hybrid" and h == 1:
            measure(k, 6, 3, tag, 12, True, p)


if __name__ == "__main__":
    for case in sys.argv[2:]:
        run(case, sys.argv[1])
