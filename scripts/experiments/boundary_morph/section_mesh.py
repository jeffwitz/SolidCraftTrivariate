"""Disposable planar construction mesh. Polygon chords, not CAD certificates."""

import numpy as np
from matplotlib.path import Path
from scipy.spatial import Delaunay, QhullError, cKDTree


def need(ok, why):
    if not ok:
        raise ValueError(why)


def cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def roll(loop):
    return np.roll(loop, -1, axis=0)


def area(loop):
    return cross(loop, roll(loop)).sum() / 2


def segments(loops):
    return np.vstack(loops), np.vstack([roll(p) for p in loops])


def simple(loops):
    # Broad phase followed by segment orientation tests. No shared vertex
    # except successive segments of one simple polygon.
    a, b = segments(loops)
    need(len(np.unique(a, axis=0)) == len(a), "repeated vertex")
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    ids = np.arange(len(a))
    for i in ids:
        hit = (
            (ids > i)
            & (lo[:, 0] <= hi[i, 0])
            & (lo[:, 1] <= hi[i, 1])
            & (hi[:, 0] >= lo[i, 0])
            & (hi[:, 1] >= lo[i, 1])
        )
        hit &= ~(np.all(a == b[i], axis=1) | np.all(b == a[i], axis=1))
        if hit.any():
            c, d = a[hit], b[hit]
            v = b[i] - a[i]
            first = cross(v, c - a[i]) * cross(v, d - a[i])
            second = cross(d - c, a[i] - c) * cross(d - c, b[i] - c)
            need(np.all((first > 0) | (second > 0)), "crossing or touching loops")
    for i, p in enumerate(loops):
        v = roll(p) - p
        need(
            not np.any((cross(v, roll(v)) == 0) & ((v * roll(v)).sum(1) <= 0)),
            "backtracking",
        )
        for j, q in enumerate(loops):
            if i != j:
                need(
                    Path(q).contains_point(p[0]) == (j == 0),
                    "outside or nested opening",
                )


def oriented(loops):
    need(len(loops) >= 2, "need an exterior and at least one opening")
    result = []
    for i, p in enumerate(loops):
        p = np.array(p, dtype=float, copy=True)
        need(
            p.ndim == 2 and p.shape[1] == 2 and len(p) >= 3 and np.isfinite(p).all(),
            "invalid boundary",
        )
        need(area(p) != 0, "zero area")
        if (area(p) > 0) != (i == 0):
            p = p[::-1]
        result.append(p)
    simple(result)
    return result


def anchor(p, depth):
    # At every vertex intersect the displaced supporting lines. Material
    # lies to the left for both the exterior and the reversed hole loops.
    e = roll(p) - p
    normal = np.column_stack((-e[:, 1], e[:, 0])) / np.linalg.norm(e, axis=1)[:, None]
    prev = np.roll(normal, 1, axis=0)
    denom = 1 + (prev * normal).sum(1)
    need((denom > 0).all(), "undefined corner")
    q = p + depth * (normal + prev) / denom[:, None]
    # A bilinear chord strip has affine determinant; check all four corners.
    for tangent in (e, roll(q) - q):
        for delta in (q - p, roll(q - p)):
            need((cross(tangent, delta) > 0).all(), "folded collar")
    return q


def anchors(loops, depth):
    inner = [anchor(p, depth) for p in loops]
    simple(inner)
    # Check that the inset lies on the material side, not across another
    # boundary. Each original hole must remain in its own enlarged hole.
    for i, (p, q) in enumerate(zip(loops, inner)):
        need(
            np.all(Path(p).contains_points(q) == (i == 0))
            and np.all(Path(q).contains_points(p) == (i != 0)),
            "invalid collar",
        )
    return inner


def inside(loops, p):
    valid = Path(loops[0]).contains_points(p)
    for hole in loops[1:]:
        valid &= ~Path(hole).contains_points(p)
    return valid


def sample(loops, h):
    # A segment's open diametral disk must stay clear of interior seeds.
    # The actual boundary edge set is checked after triangulation too.
    a, b = segments(loops)
    lo, hi = a.min(0), a.max(0)
    counts = np.ceil((hi - lo) / h)
    need(counts.prod() < 2_000_000, "mesh budget")
    counts = counts.astype(int)
    q = np.indices(counts).reshape(2, -1).T
    q = lo + (q + 0.5) * h
    q = q[inside(loops, q)]
    mid = (a + b) / 2
    radii = np.maximum(np.linalg.norm(b - a, axis=1) / 2, h / 3)
    tree = cKDTree(q)
    keep = np.ones(len(q), bool)
    for indices in tree.query_ball_point(mid, radii):
        keep[indices] = False
    need(keep.any(), "no interior seeds")
    return np.vstack((a, q[keep]))


def split_long_edges(loops, h):
    # Track each original straight chord. Qhull may place triangles made
    # entirely of samples of one chord, even when they are collinear by
    # construction. Remove only those by provenance, not a size threshold.
    result = []
    tags = []
    count = 0
    for loop in loops:
        n = np.ceil(np.linalg.norm(roll(loop) - loop, axis=1) / h)
        need(n.sum() < 100000, "boundary budget")
        result.append(
            np.vstack(
                [
                    np.linspace(a, b, int(k), endpoint=False)
                    for a, b, k in zip(loop, roll(loop), n)
                ]
            )
        )
        outgoing = np.repeat(np.arange(len(loop)) + count, n.astype(int))
        tags.append(np.column_stack((np.roll(outgoing, 1), outgoing)))
        count += len(loop)
    return result, np.vstack(tags)


def mesh(loops, h):
    loops, tags = split_long_edges(loops, h)
    pts = sample(loops, h)
    offsets = np.cumsum([0] + [len(p) for p in loops])
    labels = np.full(len(pts), -1, int)
    expected = []
    for i, (a, b) in enumerate(zip(offsets, offsets[1:])):
        ids = np.arange(a, b)
        labels[ids] = i
        expected.extend(np.sort(np.stack((ids, roll(ids)), axis=1), axis=1).tolist())
    try:
        tri = Delaunay(pts).simplices
    except QhullError as ex:
        raise ValueError("triangulation failed") from ex
    boundary_only = (tri < len(tags)).all(1)
    t = tags[tri[boundary_only]]
    keep = np.ones(len(tri), bool)
    keep[boundary_only] = ~(t[:, 0, None, :, None] == t[:, :, None, :]).any(axis=3).all(
        axis=1
    ).any(axis=1)
    tri = tri[keep & inside(loops, pts[tri].mean(1))]
    need(len(np.unique(tri)) == len(pts), "unused nodes")
    edges = np.sort(tri[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    unique, index, n = np.unique(edges, axis=0, return_inverse=True, return_counts=True)
    need(
        np.all(n <= 2) and unique[n == 1].tolist() == sorted(expected),
        "lost boundary chord",
    )
    a, b, c = pts[tri].transpose(1, 0, 2)
    signed = cross(b - a, c - a) / 2
    need(
        (signed > 0).all()
        and np.isclose(signed.sum(), sum(map(area, loops)), atol=0, rtol=1e-10),
        "material cover",
    )
    # No interior edge may have both endpoints fixed to the same potential.
    # Refine such chords using a free midpoint, then fan from the centroid
    # only in affected triangles. This removes spurious rim plateaus.
    fixed = labels[unique]
    cut = (n == 2) & (fixed >= 0).all(1) & ((fixed[:, 0] == 0) == (fixed[:, 1] == 0))
    idx = np.full(len(n), -1, int)
    idx[cut] = len(pts) + np.arange(cut.sum())
    mids = idx[index].reshape(-1, 3)
    change = (mids >= 0).any(1)
    if not change.any():
        return pts, tri, labels
    extra = []
    for k, (t, m) in enumerate(zip(tri[change], mids[change])):
        ring = np.stack((t, m), axis=1).ravel()
        ring = ring[ring >= 0]
        extra.extend(
            [(a, b, len(pts) + cut.sum() + k) for a, b in zip(ring, roll(ring))]
        )
    pts = np.vstack((pts, pts[unique[cut]].mean(1), pts[tri[change]].mean(1)))
    return (
        pts,
        np.vstack((tri[~change], extra)),
        np.pad(labels, (0, len(pts) - len(labels)), constant_values=-1),
    )
