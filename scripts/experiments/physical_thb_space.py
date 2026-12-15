"""Transverse dyadic THB extraction on a physical Q2 lattice."""

import numpy as np
from scipy import sparse
from scipy.ndimage import minimum_filter
from scipy.spatial import cKDTree
from physical_grid import boundary, basis, indices


class NoSweep(ValueError):
    pass


def sweep_markers(body, cells, job, frame):
    """Sample curvature of translated free-wall sections normal to a grid axis."""
    fixed = {
        r["select"]["feature"] for group in ("supports", "loads") for r in job[group]
    }
    tags = {r["feature"] for r in body["boundary_regions"]} - fixed
    curves = [[], []]
    pitch = min(frame["h"])
    for tag in sorted(tags):
        for c, k, t in boundary(body, cells, tag):
            net = np.array(c["field_xyz"])
            x = (net - frame["origin"]) @ frame["axes"]
            face = np.take(
                x.reshape(*(np.array(c["field_degrees"]) + 1), 3), -t, axis=k
            )
            for axis in (0, 1):
                section = face[:, :, [1 - axis, 2]]
                for i in [0, 1]:
                    # Constant projected positions along a ruled strip.
                    if np.ptp(section, axis=i).max() > 1e-9 * pitch:
                        continue
                    if np.ptp(face[:, :, axis], axis=i).max() < 1e-8 * pitch:
                        continue
                    length = (
                        np.linalg.norm(np.diff(section, axis=1 - i), axis=2)
                        .sum(axis=1 - i)
                        .max()
                    )
                    if length < 1.0e-7 * pitch:
                        continue
                    u = np.full(
                        (max(33, int(np.ceil(64 * length / pitch)) + 1), 3), 0.5
                    )
                    u[:, k] = t
                    u[:, np.delete(np.arange(3), k)[1 - i]] = np.linspace(0, 1, len(u))
                    v, _, jac = basis(c, u)
                    y = (v @ x)[:, [1 - axis, 2]]
                    a = np.diff(y, axis=0)
                    d = np.linalg.norm(a, axis=1)
                    den = d[:-1] * d[1:] * np.linalg.norm(y[2:] - y[:-2], axis=1)
                    curvature = (
                        2
                        * np.abs(a[1:, 0] * a[:-1, 1] - a[1:, 1] * a[:-1, 0])
                        / np.maximum(den, 1.0e-21 * pitch**3)
                    )
                    # A cavity curves towards the exterior normal. Convex
                    # perimeter rounds must not drive a concave-wall study.
                    n = (2 * t - 1) * np.cross(
                        jac[1:-1, :, (k + 1) % 3], jac[1:-1, :, (k + 2) % 3]
                    )
                    outer = (n @ frame["axes"])[:, [1 - axis, 2]]
                    curvature[np.sum(np.diff(a, axis=0) * outer, axis=1) <= 0] = 0
                    if np.max(curvature) * pitch > 1e-6:
                        curves[axis].append(np.column_stack((y[1:-1], curvature)))

    # An extrusion of a curved lateral contour bends in a section through
    # the support normal. Prefer the family with the largest total turning.
    def score(pieces):
        return sum(
            (np.linalg.norm(np.diff(p[:, :2], axis=0), axis=1) * p[:-1, 2]).sum()
            for p in pieces
        )

    axis = int(score(curves[1]) > score(curves[0]))
    if not curves[axis]:
        raise NoSweep("THB needs curved swept walls transverse to the clamp normal")
    m = np.vstack(curves[axis])
    if axis:
        # Keep a right-handed coordinate system after swapping in-plane axes.
        size = frame["n"] * frame["h"]
        frame.update(
            origin=frame["origin"] + frame["axes"][:, 0] * size[0],
            axes=frame["axes"][:, [1, 0, 2]] * [1, -1, 1],
            n=frame["n"][[1, 0, 2]],
            h=frame["h"][[1, 0, 2]],
        )
        m[:, 0] = size[0] - m[:, 0]
    return m


def regions(frame, marks, depth):
    """Nested unions of transverse cells. Include room for complete supports."""
    cells = np.ones(frame["n"][1:], dtype=bool)
    masks = [cells]
    for level in range(depth):
        h = frame["h"][1:] / 2**level
        sel = marks[:, 2] * min(h) > 0.12 if level >= 2 else np.ones(len(marks), bool)
        if not sel.any():
            break
        idx = np.argwhere(cells)
        dist = cKDTree(marks[sel, :2] / h).query(idx + 0.5)[0]
        cover = np.zeros_like(cells)
        cover[tuple(idx[dist <= 2.4].T)] = True
        # Preserve the pair of cardinal functions with nonzero clamp trace.
        cover[:, :2] = cover[:, :2].any(axis=1, keepdims=True)
        if not cover.any():
            break
        cells = np.repeat(np.repeat(cover, 2, axis=0), 2, axis=1)
        masks.append(cells)
    return masks


def interpolation(n):
    # A fine cardinal coefficient is a convex combination of two parents.
    j = np.arange(2 * n + 2)
    a = np.where(j % 2 == 0, 0.75, 0.25)
    return sparse.csr_matrix(
        (np.r_[a, 1 - a], (np.tile(j, 2), np.r_[j // 2, j // 2 + 1])),
        shape=(2 * n + 2, n + 2),
    )


def supported(cells):
    return minimum_filter(
        np.pad(cells, 1, constant_values=True), size=3, mode="constant", cval=1
    )


def extraction(masks):
    """Propagate retained coarse rows and replace every covered fine row."""
    maps = []
    loc = []
    for level, cells in enumerate(masks):
        node = supported(cells)
        keep = node.copy()
        if level + 1 < len(masks):
            keep &= ~supported(masks[level + 1][::2, ::2])
        rows = np.flatnonzero(keep)
        loc.append((np.argwhere(keep) - 0.5) / 2**level)
        new = sparse.csr_matrix(
            (np.ones(len(rows)), (rows, np.arange(len(rows)))),
            shape=(node.size, len(rows)),
        )
        if level:
            ref = sparse.kron(
                *[interpolation(n // 2) for n in cells.shape], format="csr"
            )
            skip = np.repeat(node.ravel(), np.diff(ref.indptr))
            ref.data[skip] = 0
            ref.eliminate_zeros()
            new = sparse.hstack([ref @ maps[-1], new], format="csr")
        maps.append(new)
    for m in maps:
        m.resize(m.shape[0], maps[-1].shape[1])
    return maps, np.vstack(loc)


def leaves(frame, masks):
    ny = frame["n"][0]
    lookup = np.zeros(masks[-1].shape, np.int32)
    rows = []
    offsets = [0]
    for depth, mask in enumerate(masks):
        selected = mask.copy()
        if depth + 1 < len(masks):
            selected &= ~masks[depth + 1][::2, ::2]
        xz = np.argwhere(selected)
        a = np.zeros(mask.shape, dtype=np.int32)
        a[selected] = np.arange(offsets[-1], offsets[-1] + len(xz))
        scale = 2 ** (len(masks) - depth - 1)
        lookup += a.repeat(scale, 0).repeat(scale, 1)
        rows.append(
            np.column_stack((np.repeat(np.arange(ny), len(xz)), np.tile(xz, (ny, 1))))
        )
        offsets.append(offsets[-1] + len(xz))
    levels = np.repeat(np.arange(len(masks)), np.diff(offsets))
    return dict(lookup=lookup, levels=levels, rows=rows, offsets=np.array(offsets))


def transform(frame, masks, layout):
    maps, loc = extraction(masks)
    ny = frame["n"][0]
    transforms = []
    for m, mask, rows in zip(maps, masks, layout["rows"]):
        n = np.array([ny, *mask.shape])
        active, dofs = np.unique(indices(rows, n).ravel(), return_inverse=True)
        a, b = np.divmod(active, m.shape[0])
        op = m[b].copy()
        op.resize(len(a), (ny + 2) * len(loc))
        op.indices += np.repeat(a * len(loc), np.diff(op.indptr)).astype(
            op.indices.dtype
        )
        if not np.allclose(op.sum(1), 1, atol=1e-12, rtol=0):
            raise ValueError("invalid THB truncation")
        transforms.append((op, dofs.reshape(-1, 27)))
    sites = np.column_stack(
        (np.repeat(np.arange(ny + 2) - 0.5, len(loc)), np.tile(loc, (ny + 2, 1)))
    )
    return transforms, sites
