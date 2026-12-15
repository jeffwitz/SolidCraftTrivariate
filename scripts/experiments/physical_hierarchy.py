"""Local tensor hierarchy with a common dyadic split pattern per level."""

from itertools import product
import numpy as np
from scipy import sparse
from physical_grid import indices, OFF
from physical_thb_space import supported


def split(a, factors):
    for axis, k in enumerate(factors):
        if k == 2:
            a = a.repeat(2, axis)
    return a


def pattern(masks):
    shapes = np.array([a.shape for a in masks])
    return shapes[1:] // shapes[:-1]


def parents(mask, factors):
    return mask[tuple(slice(None, None, int(k)) for k in factors)]


def unpack(n, sol):
    masks = [np.ones(n, bool)]
    if not 0 <= len(sol["thb"]) <= 6 or len(sol["thb"]) != len(sol["thb_splits"]):
        raise ValueError("invalid local hierarchy")
    for ids, k in zip(sol["thb"], sol["thb_splits"]):
        a = np.zeros_like(masks[-1])
        if (
            len(k) != 3
            or set(k) - {1, 2}
            or max(k) != 2
            or not ids
            or min(ids) < 0
            or max(ids) >= a.size
            or np.prod(k) * a.size > 24000000
        ):
            raise ValueError("invalid THB split")
        a.flat[ids] = True
        if a.sum() != len(ids) or np.any(a & ~masks[-1]):
            raise ValueError("non-nested THB regions")
        masks.append(split(a, k))
    return masks


def leaves(masks):
    factors = pattern(masks)
    scales = np.array([a.shape for a in masks]) // masks[0].shape
    lookup = np.zeros(masks[0].shape, np.int32)
    rows = []
    offset = 0
    for level, a in enumerate(masks):
        if level:
            lookup = split(lookup, factors[level - 1])
        selected = (
            a
            if level == len(factors)
            else a & ~parents(masks[level + 1], factors[level])
        )
        ijk = np.argwhere(selected)
        lookup[selected] = np.arange(offset, offset + len(ijk))
        rows.append(ijk)
        offset += len(ijk)
    return dict(
        rows=rows,
        scales=scales,
        lookup=lookup,
        levels=np.repeat(np.arange(len(rows)), list(map(len, rows))),
        offsets=np.cumsum([0, *map(len, rows)]),
    )


def prolong(points, k, older, old_shape):
    """Gather just the rows touching the refined domain, including the halo."""
    ind = []
    weight = []
    for delta in product(*[range(i) for i in k]):
        p = points // k + delta
        idx = np.ravel_multi_index(p.T, old_shape)
        rows = np.searchsorted(older, idx)
        if np.any(rows >= len(older)) or not np.array_equal(older[rows], idx):
            raise ValueError("missing ancestor of THB coefficient")
        ind.append(rows)
        weight.append(
            np.where(k == 1, 1, np.where(points % 2 == delta, 0.75, 0.25)).prod(1)
        )
    return sparse.csr_matrix(
        (
            np.array(weight).T.ravel(),
            np.array(ind).T.ravel(),
            np.arange(len(points) + 1) * len(ind),
        ),
        shape=(len(points), len(older)),
    )


def transform(frame, masks, lay, coarse=None):
    """At each depth retain splines fully supported here but not at the next depth."""
    scales = lay["scales"]
    factors = pattern(masks)
    layers = []
    sites = []
    size = 0
    older = old_shape = prev = None
    for level, area in enumerate(masks):
        n = np.array(area.shape)
        domain = np.argwhere(area)
        touched = np.unique(indices(domain, n))
        nodes = np.array(np.unravel_index(touched, n + 2)).T
        full = supported(area).ravel()[touched]
        keep = full.copy()
        if level < len(factors):
            keep &= ~supported(parents(masks[level + 1], factors[level])).ravel()[
                touched
            ]
        sites.append((nodes[keep] - 0.5) / scales[level])
        num = len(sites[-1])
        inj = sparse.csr_matrix(
            (np.ones(num), (np.flatnonzero(keep), np.arange(num))),
            shape=(len(touched), num),
        )
        if level:
            ref = prolong(nodes, factors[level - 1], older, old_shape)
            if coarse is not None:
                raw = ref @ raw
            ref.data[np.repeat(full, np.diff(ref.indptr))] = 0
            ref.eliminate_zeros()
            inj = sparse.hstack([ref @ prev, inj], format="csr")
        if coarse is not None:
            if not level:
                raw = sparse.eye(len(touched), format="csr")
            coarse.append(raw[keep])
        older, old_shape, prev = touched, n + 2, inj
        leaves_idx, ids = np.unique(
            indices(lay["rows"][level], n).ravel(), return_inverse=True
        )
        op = inj[np.searchsorted(touched, leaves_idx)]
        if not np.allclose(op.sum(1), 1, rtol=0, atol=1.0e-12):
            raise ValueError("invalid local THB truncation")
        layers.append((op, ids.reshape(-1, len(OFF))))
        size += keep.sum()
    for op, _ in layers:
        op.resize(op.shape[0], size)
    return layers, np.vstack(sites)
