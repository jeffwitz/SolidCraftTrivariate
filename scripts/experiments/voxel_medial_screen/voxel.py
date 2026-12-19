"""Nearest occupied-site transform of a sampled native boundary, in lattice units."""

import json
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree


def shell(body, cloud, h, phase):
    controls = np.vstack([np.asarray(p["controls"], float) for p in body["parents"]])
    xyz = controls[:, :3] / controls[:, 3:]
    origin = xyz.min(0) + (np.asarray(phase) - 3) * h
    shape = np.ceil((xyz.max(0) - origin) / h + 4).astype(int)
    source = np.full(shape, -1, np.int32)
    best = np.full(shape, np.inf)
    for region, points in cloud(h):
        x = (points - origin) / h
        q = np.rint(x).astype(int)
        idx = np.ravel_multi_index(q.T, shape)
        delta = np.sum((x - q) ** 2, axis=1)
        np.minimum.at(best.ravel(), idx, delta)
        source.ravel()[idx[delta == best.ravel()[idx]]] = region
    labels = {}
    lookup = []
    for f in body["boundary_regions"]:
        key = json.dumps([f["feature"], f["lineage"]], sort_keys=True)
        lookup.append(labels.setdefault(key, len(labels)))
    return source, np.array(lookup, dtype=np.int32), origin


def transform(source):
    occupied = source >= 0
    inside = ndi.binary_fill_holes(occupied) & ~occupied
    if not inside.any():
        raise ValueError("empty interior")
    feet = ndi.distance_transform_edt(
        ~occupied, return_distances=False, return_indices=True
    )
    nearest = np.ravel_multi_index(feet, source.shape).astype(np.int32)
    return inside, nearest


def norm(x):
    return np.linalg.norm(x, axis=-1)


def separated(a, b):
    x, y = norm(a), norm(b)
    return (
        (np.maximum(x, y) <= 1.35 * np.minimum(x, y))
        & ((a * b).sum(-1) <= 0.5 * x * y)
        & (x * y > 0)
    )


def sheets(inside, nearest, source, lookup):
    labels = lookup[source.ravel()[nearest]]
    pieces = []
    for k in range(3):
        a, b = [slice(None)] * 3, [slice(None)] * 3
        a[k], b[k] = slice(None, -1), slice(1, None)
        a, b = tuple(a), tuple(b)
        q = np.argwhere(inside[a] & inside[b] & (labels[a] != labels[b]))
        step = np.eye(3, dtype=int)[k]
        idx = np.stack([nearest[tuple(x.T)] for x in (q, q + step)], axis=1)
        feet = np.stack(np.unravel_index(idx, source.shape), axis=-1)
        p = q + 0.5 * step
        rays = feet - p[:, None, :]
        keep = (
            separated(rays[:, 0], rays[:, 1])
            & (norm(feet[:, 0] - q) >= 2)
            & (norm(feet[:, 1] - q - step) >= 2)
        )
        pieces.append((p[keep], feet[keep], source.ravel()[idx[keep]]))
    return tuple(np.concatenate(v) for v in zip(*pieces))


def chunks(tree, x, radius):
    for i in range(0, len(x), 4096):
        groups = tree.query_ball_point(x[i : i + 4096], radius)
        n = np.array(list(map(len, groups)))
        yield np.repeat(np.arange(i, i + len(n)), n), np.concatenate(groups)


def seams(p, feet, labels):
    # A third competitor must win on another sheet edge in a 2h neighbourhood.
    result = np.zeros(len(p), bool)
    for i, j in chunks(cKDTree(p), p, 2):
        for k in range(2):
            other = (labels[j, k, None] != labels[i]).all(1)
            q = i[other]
            c = feet[j[other], k] - p[q]
            a, b = (feet[q, t] - p[q] for t in range(2))
            result[q[separated(a, c) & separated(b, c)]] = True
    return result


def ends(p, feet, labels):
    result = np.zeros(len(p), bool)
    pairs, group = np.unique(np.sort(labels, axis=1), axis=0, return_inverse=True)
    for pair in range(len(pairs)):
        ids = np.flatnonzero(group == pair)
        x = p[ids]
        mean = np.zeros_like(x)
        for i, j in chunks(cKDTree(x), x, 3):
            ok = i != j
            d = x[j[ok]] - x[i[ok]]
            np.add.at(mean, i[ok], d / norm(d)[:, None])
        count = cKDTree(x).query_ball_point(x, 3, return_length=True) - 1
        rays = feet[ids] - x[:, None]
        directions = rays / norm(rays)[..., None]
        n = directions[:, 0] - directions[:, 1]
        n /= norm(n)[:, None]
        tangent = mean - n * (n * mean).sum(1)[:, None]
        result[ids] = (count >= 6) & (norm(tangent) > 0.45 * count)
    return result


def screen(source, lookup, h, volume):
    inside, nearest = transform(source)
    occupied = np.argwhere(source >= 0)
    voxel_volume = (inside.sum() + 0.5 * len(occupied)) * h**3
    error = abs(voxel_volume / volume - 1)
    if not error <= 0.02:
        raise ValueError(("volume gate", error, voxel_volume))
    tree = cKDTree(occupied)
    q = np.flatnonzero(inside)
    ids = np.random.default_rng(20261219).choice(q, 128, replace=False)
    points = np.array(np.unravel_index(ids, source.shape)).T
    feet = np.array(np.unravel_index(nearest.ravel()[ids], source.shape)).T
    check = h * abs(tree.query(points)[0] - norm(feet - points)).max()
    if not check <= 1e-8:
        raise ValueError("EDT mismatch")
    p, feet, regions = sheets(inside, nearest, source, lookup)
    labels = lookup[regions]
    seam = seams(p, feet, labels)
    end = ends(p, feet, labels)
    if not seam.any() or not end.any():
        raise ValueError("empty detector")
    stats = dict(
        shape=list(source.shape),
        volume=float(voxel_volume),
        volume_error=float(error),
        edt_error=float(check),
        occupied=len(occupied),
        lineages=len(np.unique(lookup)),
        regions_represented=len(np.unique(source[source >= 0])),
        sheet=len(p),
        seam=int(seam.sum()),
        end=int(end.sum()),
        union=int((seam | end).sum()),
    )
    return (
        stats,
        tree,
        dict(points=p, feet=feet, regions=regions, labels=labels, seam=seam, end=end),
    )
