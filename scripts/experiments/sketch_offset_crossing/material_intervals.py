"""Direct CSG quadrature: positive Cartesian products at each sweep station."""

import hashlib
import json
from zipfile import ZipFile
from itertools import product
import numpy as np
from scipy.interpolate import CubicSpline, BSpline
from history import parse, require, Path, extrema, roots
from turn_sector import normal

ROOT = Path(__file__).resolve().parents[3]
REF = ROOT / "docs/results/opening-bevel-fit"


def inputs():
    hashes = dict(
        line.split()[::-1] for line in (REF / "inputs.sha256").read_text().splitlines()
    )
    with ZipFile(REF / "inputs.zip") as archive:

        def read(name):
            raw = archive.read(name)
            require(hashlib.sha256(raw).hexdigest() == hashes[name], "source changed")
            return json.loads(raw)

        doc = read("feature.json")
        job = read("job.json")
    d = parse(doc["section"], doc["edits"])
    require(np.array_equal(d.axes, np.eye(3)) and d.radius > 0, "benchmark frame")
    return d, job


def axes(d):
    turns = [d.side[i](t) for x, i, t in extrema(d.side)]
    for k, (a, b) in enumerate(d.box):
        x = np.linspace(a, b, int(np.ceil((b - a) / 3)) + 1)
        if k != 1:
            mid = (x[1:] + x[:-1]) / 2
            x = np.sort(
                np.r_[
                    x,
                    mid[
                        np.min(abs(mid[:, None] - np.array(turns)[:, k // 2]), axis=1)
                        < 5
                    ],
                ]
            )
        yield BSpline(np.r_[a, a, x, b, b], np.eye(len(x) + 1), 2, extrapolate=False)


def quad(edges, q):
    r, w = np.polynomial.legendre.leggauss(q)
    t = np.unique(edges)
    h = np.diff(t) / 2
    return (t[:-1, None] + h[:, None] * (1 + r)).ravel(), (h[:, None] * w).ravel()


def contour(arcs, depth=0.0):
    # At small authored tangent disagreements share a single end normal.
    for i, c in enumerate(arcs):
        if not depth:
            yield c
            continue
        t = np.linspace(0, 1, 513)
        n = normal(c(t, 1))
        for k, other in [
            (0, arcs[i - 1](1.0, 1)),
            (-1, arcs[(i + 1) % len(arcs)](0.0, 1)),
        ]:
            v = normal(other) + n[k]
            n[k] = v / np.linalg.norm(v)
        yield CubicSpline(t, c(t) + depth * n)


def chart(arcs, knots, depth=0.0):
    pieces = []
    events = []
    for c in contour(arcs, depth):
        if depth:
            x = CubicSpline(c.x, c(c.x)[:, 0])
            z = CubicSpline(c.x, c(c.x)[:, 1])
            turns = x.derivative().roots(extrapolate=False)
            for k in knots:
                events.extend(x(z.solve(k, extrapolate=False)))
        else:
            turns = roots(c, 0, 1)
            for k in knots:
                coeff = c.c.copy()
                coeff[:, 1] -= k
                events.extend(c(roots(BSpline(c.t, coeff, 3), 1))[:, 0])
        t = np.unique(np.r_[0.0, turns, 1.0])
        events.extend(c(t)[:, 0])
        for a, b in zip(t, t[1:]):
            if c(a)[0] > c(b)[0]:
                a, b = b, a
            pieces.append((c, a, b))
    return pieces, events


def hit(pieces, x):
    vals = np.full((len(x), len(pieces)), np.nan)
    for i, (c, a, b) in enumerate(pieces):
        inside = (c(a)[0] < x) & (x < c(b)[0])
        q = x[inside]
        if not len(q):
            continue
        lo = np.full(len(q), a)
        hi = np.full(len(q), b)
        for _ in range(50):
            mid = (lo + hi) / 2
            lower = c(mid)[:, 0] < q
            lo = np.where(lower, mid, lo)
            hi = np.where(lower, hi, mid)
        vals[inside, i] = c(mid)[:, 1]
    count = np.isfinite(vals).sum(1)
    require(np.all((count == 0) | (count == 2)), "not two graphs")
    lo, hi = np.sort(vals)[:, :2].T
    return np.nan_to_num(lo), np.nan_to_num(hi)


def stations(edges, q):
    # Flatten square-root endpoints; X extrema are quadrature events only.
    x = np.unique(edges)
    x = x[np.r_[True, np.diff(x) > 64 * np.finfo(float).eps * np.ptp(x)]]
    r, w = quad([0.0, np.pi], q)
    h = np.diff(x) / 2
    return (x[:-1, None] + h[:, None] * (1 - np.cos(r))).ravel(), (
        h[:, None] * w * np.sin(r)
    ).ravel()


def regions(d, splines, q, traces=None):
    (a, b), (_, D), (z0, H) = d.box
    R = d.radius
    top = H - R
    lip = d.bevel
    floor = d.depth
    kx, ky, kz = [np.unique(s.t) for s in splines]
    bore, Y = chart(d.bore, ky)
    side, Z = chart(d.side, kz)
    require(
        min(Y) > a + R and max(Y) < b - R and min(Z) > a and max(Z) < b,
        "projection bounds",
    )
    require(
        min(c.c[:, 1].min() for c in d.side) > z0 + lip
        and max(c.c[:, 1].max() for c in d.side) < top - lip,
        "round clearance",
    )

    def rule(weight, *ends):
        data = np.column_stack(np.broadcast_arrays(weight, *ends))
        widths = data[:, 2::2] - data[:, 1::2]
        need = (widths >= 0).all(1)
        require(np.all(need), "negative interval")
        return data

    def opening(x, p, low, high):
        lo, hi = hit(p, x)
        ok = lo != hi
        return [(low, np.where(ok, lo, high), np.ones(len(x), bool)), (hi, high, ok)]

    # Solid back and crossed domain below the upper fillet.
    yield "back", rule(1.0, a, b, floor, D, z0, top)
    x, w = stations([*kx, *Y, *Z], q)
    for (lo, r, u), (g, h, v) in product(
        opening(x, bore, lip, floor), opening(x, side, z0, top)
    ):
        row = rule(w, x, x, lo, r, g, h)
        yield "middle", row[u & v]
    # Chamfer: the setback falls linearly with actual depth.
    ys, weights = quad([0.0, lip], q)
    for y, dy in zip(ys, weights):
        p, z = (
            chart(d.side, kz, lip - y)
            if traces is None
            else chart(traces.entrance(y), kz)
        )
        x, w = stations([*kx, *z], q)
        for g, h, v in opening(x, p, z0, top):
            yield "front", rule(w * dy, x, x, y, y, g, h)[v]

    # Upper round at angle theta; nested rectangle eroded on all sides.
    def cap(s, z, weight, tag):
        x, w = stations([a + s, b - s, *kx[(kx > a + s) & (kx < b - s)], *Y], q)
        for lo, r, u in opening(x, bore, s, D - s):
            yield tag, rule(w * weight, x, x, lo, r, z, z)[u]

    theta, ww = quad(np.linspace(0, np.pi / 2, 5), q)
    rule_cap = (
        zip(R * (1 - np.cos(theta)), top + R * np.sin(theta), R * np.cos(theta) * ww)
        if traces is None
        else traces.cap_rule(q)
    )
    for s, z, weight in rule_cap:
        yield from cap(s, z, weight, "round")
    yield from cap(R, H, 1.0, "load")


def domain(d, splines, q, traces=None):
    grouped = {}
    for key, rows in regions(d, splines, q, traces):
        grouped.setdefault(key, []).append(rows)
    blocks = {k: np.vstack(v) for k, v in grouped.items()}
    sizes = {}
    for key, v in blocks.items():
        h = v[:, 2::2] - v[:, 1::2]
        sizes[key] = float(v[:, 0] @ np.where(h == 0, 1.0, h).prod(1))
    area = sizes.pop("load")
    load = blocks.pop("load")
    return (
        np.vstack(list(blocks.values())),
        load,
        dict(volume=sum(sizes.values()), area=area, **sizes),
    )
