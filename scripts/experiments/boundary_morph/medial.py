"""Discrete competition between distinct wall components on the guide mesh."""

import numpy as np
from section_mesh import roll, need


def distances(points, loop):
    # True point-to-chord distances at mesh vertices; linear interpolant
    # inside triangles only. No sampling of the distance along a chord.
    e = roll(loop) - loop
    squared = (e * e).sum(1)
    result = []
    for first in range(0, len(points), 256):
        x = points[first : first + 256, None, :] - loop
        u = np.clip(np.einsum("ijk,jk->ij", x, e) / squared, 0, 1)
        x -= u[:, :, None] * e
        result.extend(np.sqrt(np.einsum("ijk,ijk->ij", x, x).min(1)))
    return np.array(result)


def ridge(points, tri, dist, i, j):
    # Intersect di=dj with each triangle in barycentric coordinates, then
    # clip by di<=dk for every other component. Includes junction endpoints.
    diff = dist[:, i] - dist[:, j]
    mask = diff[tri] < 0
    t = tri[mask.any(1) & ~mask.all(1)]
    if not len(t):
        return None
    a = t.ravel()
    b = np.roll(t, 1, axis=1).ravel()
    change = (diff[a] < 0) != (diff[b] < 0)
    a, b = a[change], b[change]
    data = np.column_stack((points, dist))
    alpha = diff[a] / (diff[a] - diff[b])
    left, right = (
        (data[a] + alpha[:, None] * (data[b] - data[a]))
        .reshape(len(t), 2, -1)
        .transpose(1, 0, 2)
    )
    lo = np.zeros(len(t))
    hi = np.ones(len(t))
    for k in range(dist.shape[1]):
        if k in (i, j):
            continue
        x = left[:, k + 2] - left[:, i + 2]
        y = right[:, k + 2] - right[:, i + 2]
        lo[(x < 0) & (y < 0)] = 2
        hit = (x < 0) & (y >= 0)
        lo[hit] = np.maximum(lo[hit], x[hit] / (x[hit] - y[hit]))
        hit = (x >= 0) & (y < 0)
        hi[hit] = np.minimum(hi[hit], x[hit] / (x[hit] - y[hit]))
    span = lo < hi
    if not span.any():
        return None
    segment = (
        left[:, None, :]
        + np.stack([lo, hi], axis=1)[:, :, None] * (right - left)[:, None, :]
    )
    segment = segment[span]
    return segment[:, :, :2], float(segment[:, :, 2 + i].min())


def competition(g):
    d = np.column_stack([distances(g.points, p) for p in g.collars])
    need(np.isfinite(d).all(), "invalid competition distances")
    pairs = {}
    for i in range(len(g.collars)):
        for j in range(i + 1, len(g.collars)):
            event = ridge(g.points, g.tri, d, i, j)
            if event is not None:
                pairs[i, j] = event
    return pairs


def metric_groups(count, contacts):
    # Earliest inter-hole contacts under equal-speed growth; exterior
    # competition clips the ridges but is never unioned with a hole.
    groups = [frozenset([i]) for i in range(1, count + 1)]
    accepted = set(groups)
    from itertools import groupby

    times = sorted((r, i, j) for (i, j), (_, r) in contacts.items() if i != 0)
    for _, equal in groupby(times, key=lambda x: x[0]):
        for r, i, j in equal:
            a = next(g for g in groups if i in g)
            b = next(g for g in groups if j in g)
            if a != b:
                groups.remove(a)
                groups.remove(b)
                groups.append(a | b)
        accepted.update(groups)
    return {tuple(sorted(g)) for g in accepted}
