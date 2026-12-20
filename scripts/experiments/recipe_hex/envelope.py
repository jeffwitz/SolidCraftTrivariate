"""Boundary certificate and end-to-end gates against original sketch entities."""

from collections import defaultdict
import numpy as np
from src.exact.bernstein import (
    Q,
    align,
    cross,
    derivative,
    positive,
    compose,
    mul,
    restrict,
)
from bevel import metric, winding_one
from facecheck import kind


def loops(edges):
    graph = defaultdict(set)
    for x, y in edges:
        graph[x].add(y)
        graph[y].add(x)
    assert graph and all(len(v) == 2 for v in graph.values())
    groups = []
    while graph:
        todo = [next(iter(graph))]
        count = 0
        while todo:
            h = todo.pop()
            if h in graph:
                todo.extend(graph.pop(h))
                count += 1
        groups.append(count)
    return sorted(groups)


def planar(f, k, v):
    return np.array_equal(f[..., k], v * f[..., 3])


def cylinder(f, s):
    x0, x1, y0, y1, h = s.bounds
    r = s.radius
    for axis, centers in enumerate(((x0 + r, x1 - r), (y0 + r, y1 - r))):
        for center in centers:
            for p in (f, f.swapaxes(0, 1)):
                c = p[:, :, [axis, 2, 3]]
                if not (c == c[:, :1]).all():
                    continue
                x, z, w = c[:, 0].T
                a, b = x - center * w, z - (h - r) * w
                if (
                    np.array_equal(mul(a, a) + mul(b, b), r * r * mul(w, w))
                    and min(b) >= 0
                ):
                    return
    raise ValueError("not an outer cylinder")


def trace(inc, tag, plane, k, v):
    rows = {}
    for _, name, f, _ in inc.external.values():
        if kind(name) != tag:
            continue
        assert np.all(f[..., 3] == 1)
        for edge in [f[0], f[-1], f[:, 0], f[:, -1]]:
            if not planar(edge, k, v):
                continue
            _, rail, a, b = name
            key = rail, min(a, b), max(a, b)
            assert key not in rows
            rows[key] = edge[:, plane]
    return rows


def original(c, curve):
    # Orient from the sketch, not from either volume chart.
    return (
        curve
        if sum((curve[0] - c[0]) ** 2) < sum((curve[-1] - c[0]) ** 2)
        else curve[::-1]
    )


def monotone(v):
    marks = [int(x > 0) for x in v if x]
    return sum(a != b for a, b in zip(marks, marks[1:]))


def run(c, wall, delta, d, eps):
    # Independent coefficient comparison on the restriction reconstructed
    # from the exterior rim. X changes only at common-clock endpoints.
    x = wall[:, 0]
    dx = derivative(x)
    affine = min(dx) == max(dx)
    if affine:
        u = c[:, 0].copy()
        u[0], u[-1] = x[0], x[-1]
        xi = (u - x[0]) / (x[-1] - x[0])
        assert positive(derivative(xi), 6)
        test = compose(wall, xi)
        shift = None if delta is None else compose(delta, xi)
    else:
        test = wall
        shift = delta
    t, f = align(test, c)
    for k, budget in enumerate([eps / 16, eps]):
        res = t[:, k] - f[:, k]
        assert positive(budget - res, 10) and positive(budget + res, 10)
    if shift is not None:
        assert metric(derivative(c), shift, d, eps)
    # At common-x comparisons the other ordinate must be a regular graph.
    if affine:
        v, w = derivative(c).T
        v = v if v[0] > 0 else -v
        assert positive(8 * v - w, 8) and positive(8 * v + w, 8)
    return affine


def profile(stock, axis, inc, bevel):
    x0, x1, y0, y1, h = stock.bounds
    r = stock.radius
    d = stock.depth
    k = 1 if axis else 2
    plane = [0, 3 - k]
    raw = trace(
        inc, "lateral" if axis else "through", plane, k, stock.floor if axis else Q(0)
    )
    shifted = trace(inc, "bevel", plane, k, y0) if axis and bevel else None
    if shifted:
        assert set(raw) == set(shifted)
    center = sum(c.sum(0) for _, c in stock.curves[axis]) / (
        4 * len(stock.curves[axis])
    )
    lower = np.array([x0 + r, Q(0) if axis else y0 + r])
    upper = np.array([x1 - r, h - r if axis else stock.floor])
    eps = min(Q(1, 5000), d / 1024)
    wall_loop = []
    front_loop = []
    mark = []
    ranges = []
    for name, c in stock.curves[axis]:
        prev = Q(0)
        for key in sorted(k for k in raw if k[0] == name):
            _, a, b = key
            assert prev == a < b
            prev = b
            p = restrict(c, a, b)
            f = original(p, raw[key])
            g = f
            if shifted:
                candidate = shifted[key]
                # Bevel and bottom may have been elevated to different degrees.
                g = original(f, candidate)
                f, g = align(f, g)
            affine = run(p, f, g - f if shifted else None, d, eps)
            if not affine:
                ranges.append((min(f[:, 0]), max(f[:, 0])))
            mark.extend(derivative(f)[:, 0])
            wall_loop.append(f)
            front_loop.append(g)
            assert (
                (f > lower).all()
                and (f < upper).all()
                and (g > lower).all()
                and (g < upper).all()
            )
            v, w = derivative(f), derivative(g)
            for t in [
                cross(v, f - center),
                cross(w, g - center),
                cross(v, g - center) + cross(w, f - center),
            ]:
                assert positive(t, 10)
            if shifted:
                assert positive(cross(v, g - f), 8) and positive(cross(w, g - f), 8)
        assert prev == 1
    assert len(raw) == len(wall_loop) and monotone(mark + [mark[0]]) == 2
    for loop in [wall_loop, front_loop]:
        assert all(np.array_equal(a[0], loop[i - 1][-1]) for i, a in enumerate(loop))
        winding_one(loop, center)
    return ranges


def envelope(inc, stock, rims, bevel):
    x0, x1, y0, y1, h = stock.bounds
    planes = {
        "floor": (1, stock.floor),
        "front": (1, y0),
        "back": (1, y1),
        "top": (2, h),
        "base": (2, Q(0)),
    }
    for _, tag, f, _ in inc.external.values():
        t = kind(tag)
        if t in planes:
            assert planar(f, *planes[t])
        elif t == "round":
            cylinder(f, stock)
        elif t == "end":
            assert planar(f, 0, x0) or planar(f, 0, x1)
    a, b = [profile(stock, k, inc, bevel) for k in (0, 1)]
    assert all(low_coord > v or u > r for low_coord, r in a for u, v in b)
    seams = loops(rims["lateral", "through"])
    assert len(seams) == 1
    for key in [
        ("base", "through"),
        ("through", "top"),
        ("floor", "lateral"),
        ("round", "top"),
    ]:
        assert len(loops(rims[key])) == 1
    if bevel:
        assert (
            len(loops(rims["bevel", "front"]))
            == len(loops(rims["bevel", "lateral"]))
            == 1
        )
        assert all(
            p[1] == (y0 + stock.depth) * p[3]
            for e in rims["bevel", "lateral"]
            for p in e
        )
    else:
        assert len(loops(rims["front", "lateral"])) == 1
    return seams
