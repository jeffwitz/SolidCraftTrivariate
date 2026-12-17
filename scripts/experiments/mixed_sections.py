"""Section moments on Cartesian leaves of a certified direct mixed sweep.

Only for the private stream from the Rust mixed_moments example. Geometry
and coverage are properties of that constructor. Root locations, circle
quadrature and integration arithmetic here are numerical.
"""

from fractions import Fraction
from math import ceil, floor, pi
import numpy as np
from scipy.optimize import brentq
import physical_grid as pg


def read(stream):
    tag, count, partial, v, p, *a = next(stream).split()
    if tag != "N" or len(a) != 12:
        raise ValueError("bad mixed header")
    axes = np.array([float(Fraction(t)) for t in a]).reshape(4, 3)
    axes[1] *= -1
    sections, caps, raw = [], [], []
    for line in stream:
        kind, *data = line.split()
        if kind == "E" and not data:
            break
        if kind == "B" and len(data) in (40 * 4, 64 * 4):
            raw.append(np.array(data, float).reshape(-1, 4))
        elif kind == "S" and len(data) == 20:
            sections.append(np.array(list(map(Fraction, data)), object).reshape(5, 4))
        elif kind == "R" and len(data) == 10:
            caps.append(np.array(list(map(Fraction, data)), object))
        else:
            raise ValueError("bad mixed section")
    else:
        raise ValueError("truncated sweep")
    if not sections or (raw and len(raw) != int(count)):
        raise ValueError("bad section count")
    ref = float(Fraction(v)) + pi * float(Fraction(p))
    return dict(
        count=int(count),
        partial=int(partial),
        volume=ref,
        axes=axes[:3].T,
        origin=axes[3],
        sections=sections,
        caps=caps,
        raw=raw,
    )


def bounds(model):
    a = np.stack(model["sections"])
    lo = a[:, [0, 1, 3]].min(axis=(0, 2))
    hi = a[:, [0, 2, 4]].max(axis=(0, 2))
    if model["caps"]:
        hi[2] = max(hi[2], max(c[1] for c in model["caps"]))
    return lo, hi


def frame(model, count):
    lo, hi = bounds(model)
    size = np.array(hi - lo, float)
    if count < 3 or np.any(size <= 0):
        raise ValueError("invalid box or grid count")
    n = np.maximum(3, np.rint(count * size / size.max()).astype(int))
    axes = model["axes"]
    return dict(
        origin=model["origin"] + axes @ np.array(lo, float), axes=axes, h=size / n, n=n
    )


def full_cells(model, n, cover=None):
    """Sufficient inclusion by interval union across all sweep stations.

    For every x slab take the union of certified inner rectangles.
    Across slabs intersect the masks for every x bin with positive overlap.
    Ignore warped bands in this proof. No classification by sample or volume.
    """
    lo, hi = bounds(model)
    step = (hi - lo) / [int(x) for x in n]
    slabs = {}
    # Both the original and regrouped rectangles are sufficient proofs.
    # Combine masks, never add their integrals.
    sources = (model,) if cover is None or cover is model else (model, cover)
    for source in sources:
        for x, y, Y, z, Z in source["sections"]:
            slab = slabs.setdefault((x[0], x[-1]), [])
            slab.append((max(y), min(Y), max(z), min(Z)))
    full = np.ones(n, bool)
    last = lo[0]
    for (a, b), areas in sorted(slabs.items()):
        if a != last or b <= a:
            raise ValueError("incomplete sweep")
        last = b
        covered = np.zeros(n[1:], bool)
        for y, Y, z, Z in areas:
            j = ceil((y - lo[1]) / step[1])
            k = ceil((z - lo[2]) / step[2])
            covered[
                j : floor((Y - lo[1]) / step[1]), k : floor((Z - lo[2]) / step[2])
            ] = True
        full[floor((a - lo[0]) / step[0]) : ceil((b - lo[0]) / step[0])] &= covered
    if last != hi[0]:
        raise ValueError("truncated sweep")
    return full


def events(graph):
    """All crossings with integer knots, bracketing each monotone branch."""
    a, b, c, d = graph
    u, v, w = b - a, c - b, d - c

    def at(t):
        s = 1 - t
        return s**3 * a + 3 * s * t * (s * b + t * c) + t**3 * d

    pieces = [0.0, 1.0]
    if min(u, v, w) < 0 < max(u, v, w):
        pieces.extend(
            r.real
            for r in np.roots([u - 2 * v + w, 2 * (v - u), u])
            if np.isreal(r) and 0 < r.real < 1
        )
    pieces.sort()
    for left, r in zip(pieces, pieces[1:]):
        low, high = sorted([at(left), at(r)])
        for k in range(floor(low) + 1, ceil(high)):
            yield brentq(lambda t: at(t) - k, left, r, xtol=np.finfo(float).eps)


def sweep(q, rule, constant):
    # A branch has at most degree 2 + 3*4 + 2*3*5 = 44.
    breaks = sorted({0.0, 1.0}.union(*(events(g) for g in q)))
    for a, b in zip(breaks, breaks[1:]):
        t = a + (b - a) * rule[0]
        s = 1 - t
        values = q @ np.array([s**3, 3 * t * s**2, 3 * s * t**2, t**3])
        # A constant rail on a knot plane bounds an exactly empty neighbour.
        # Evaluating its partition of unity in floating point can leak mass.
        values[constant] = q[constant, :1]
        x, y, Y, z, Z = values
        dx = 3 * np.diff(q[0]) @ np.array([s * s, 2 * s * t, t * t])
        yield 0, x, (y, Y), (z, Z), rule[1] * dx * (b - a)


def cap(q, rule):
    # Lower rectangle to upper rectangle. A moving side is displaced
    # by r(1-cos(theta)). Height is z0+r sin(theta).
    z, Z = q[:2]
    base = q[[2, 3, 6, 7]]
    delta = q[[4, 5, 8, 9]] - base
    breaks = {0.0, pi / 2}
    for left, d in zip(base, delta):
        low, high = sorted([left, left + d])
        for k in range(floor(low) + 1, ceil(high)):
            breaks.add(np.arccos(np.clip(1 - (k - left) / d, 0.0, 1.0)))
    for k in range(floor(z) + 1, ceil(Z)):
        breaks.add(np.arcsin((k - z) / (Z - z)))
    knots = sorted(breaks)
    for a, b in zip(knots, knots[1:]):
        t = a + (b - a) * rule[0]
        x, X, y, Y = base[:, None] + delta[:, None] * (1 - np.cos(t))
        yield (
            2,
            z + (Z - z) * np.sin(t),
            (x, X),
            (y, Y),
            rule[1] * (b - a) * (Z - z) * np.cos(t),
        )


def primitives(pair, rows):
    # Clip each moving side, in leaf coordinates. Powers include degree 0.
    a, b = np.clip(np.array(pair)[:, :, None] - rows, 0, 1)
    p = np.arange(1, 6)
    return (b[:, :, None] ** p - a[:, :, None] ** p) / p


def deposit(out, selected, axis, x, y, z, w):
    # Permute the tensor so the slicing axis is first.
    i = int(np.clip(np.floor(x[len(x) // 2]), 0, selected.shape[axis] - 1))
    first = (axis + 1) % 3
    last = (axis + 2) % 3
    ids = selected.transpose(axis, first, last)[i]
    j, k = np.where(ids >= 0)
    use = (j < max(y[1])) & (j + 1 > min(y[0])) & (k < max(z[1])) & (k + 1 > min(z[0]))
    j, k = j[use], k[use]
    if not len(j):
        return
    a = w[:, None] * (x[:, None] - i) ** np.arange(5)
    b, c = primitives(y, j), primitives(z, k)
    values = np.einsum("ti,tjb,tjc->jibc", a, b, c, optimize=True)
    view = out.transpose(0, 1 + axis, 1 + first, 1 + last)
    view[ids[j, k]] += values


def top(force, x, y, w):
    # Area moments on the flat end. Evaluate the Q2 trace at the
    # upper knot on the last row of leaves.
    i = int(np.clip(np.floor(x[len(x) // 2]), 0, len(force) - 1))
    rows = np.arange(force.shape[1])
    C = np.array([[0.5, 0.5, 0], [-1.0, 1.0, 0.0], [0.5, -1.0, 0.5]])
    a = (w[:, None] * (x[:, None] - i) ** np.arange(3)) @ C
    b = primitives(y, rows)[:, :, :3] @ C
    force[i, :, :] += np.einsum("ti,tjk,l->jikl", a, b, [0.0, 0.5, 0.5]).reshape(
        len(rows), 27
    )


def level(model, n, rows, shortcut=True, order=23, *, cover=None):
    if cover is None:
        cover = model
    lo, hi = bounds(model)
    h = (hi - lo) / [int(x) for x in n]
    # Only the lookup needs the bounding grid. A deep THB band can occupy
    # a tiny fraction of it. Keep the 125 powers in caller leaf order.
    selected = np.full(n, -1, dtype=np.int32)
    ids = tuple(rows.T)
    selected[ids] = np.arange(len(rows))
    out = np.zeros((len(rows), 5, 5, 5))
    full = full_cells(model, n, cover)[ids] if shortcut else np.zeros(len(rows), bool)
    p = 1 / np.arange(1, 6)
    out[full] = np.einsum("i,j,k->ijk", p, p, p)
    selected[tuple(rows[full].T)] = -1
    force = np.zeros((*n[:2], 27))
    rule = pg.gauss(1, order)
    samples = 0
    for g in cover["sections"]:
        q = np.array(
            [(row - lo[i]) / h[i] for row, i in zip(g, [0, 1, 1, 2, 2])], float
        )
        load = all(t == hi[2] for t in g[4])
        # Compare original rational controls before conversion to grid floats.
        constant = np.all(g == g[:, :1], axis=1)
        for part in sweep(q, rule, constant):
            deposit(out, selected, *part)
            if load:
                top(force, part[1], part[2], part[-1])
            samples += order
    for g in cover["caps"]:
        q = np.array(
            [(t - lo[i]) / h[i] for t, i in zip(g, [2, 2, 0, 0, 0, 0, 1, 1, 1, 1])],
            float,
        )
        for part in cap(q, rule):
            deposit(out, selected, *part)
            samples += order
        # Flat rectangle remaining at the highest station.
        a, b, y, Y = q[[4, 5, 8, 9]]
        knots = [a, *range(floor(a) + 1, ceil(b)), b]
        for left, r in zip(knots, knots[1:]):
            top(
                force,
                left + (r - left) * rule[0],
                (np.full(order, y), np.full(order, Y)),
                (r - left) * rule[1],
            )
    h = np.array(h, float)
    f = force[ids[:2]] * (h[0] * h[1])
    f[rows[:, 2] != n[2] - 1] = 0
    return out.reshape(-1, 125) * h.prod(), f, samples, int(full.sum())
