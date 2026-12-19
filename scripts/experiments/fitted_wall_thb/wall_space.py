"""Truncate transverse cardinal splines on a native section, not in world space."""

import json
import numpy as np
from scipy import sparse
from physical_thb_space import extraction, supported, interpolation
from run import require


def records():
    return json.loads(
        require(
            "mark.json",
            "24981d00b9de0da8524e75d2603bfb0f21b5fa75dda6264cb54f6307bcb250f3",
        )
    )


def eligible(n, side):
    a = np.zeros((n + 2, n + 2), bool)
    a[2:-2, 2 if side else 0 : None if side else -2] = True
    return a


def space(masks, side):
    maps, _ = extraction(masks)
    labels = []
    for lev, mask in enumerate(masks):
        keep = supported(mask)
        if lev + 1 < len(masks):
            keep &= ~supported(masks[lev + 1][::2, ::2])
        ok = eligible(len(mask), side).ravel()
        labels.extend((lev, int(k)) if ok[k] else None for k in np.flatnonzero(keep))
    T = maps[-1][:, [p is not None for p in labels]].tocsr()
    T.eliminate_zeros()
    if np.any(~eligible(len(masks[-1]), side).ravel()[T.nonzero()[0]]):
        raise ValueError("external jet")
    return [p for p in labels if p is not None], T


def step(old, new, n):
    # Surviving coarse functions keep their coefficient. The dropped
    # (truncated) part goes to the newly selected fine cardinal rows.
    a, A = old
    b, B = new
    S = interpolation(n)
    R = sparse.kron(S, S, format="csr") @ A
    ids = {p: j for j, p in enumerate(a)}
    identity = sparse.eye(len(a), format="csr")
    P = sparse.vstack(
        [identity[ids[p]] if p in ids else R[p[1]] for p in b], format="csr"
    )
    if np.max(abs((B @ P - R).data), initial=0) > 1e-10:
        raise ValueError("non-nested hierarchy")
    return P


def hierarchy(n, side, marks, depth):
    masks = [np.ones((n, n), bool)]
    spaces = [space(masks, side)]
    ops = []
    for indices in marks[:depth]:
        sel = np.zeros_like(masks[-1])
        sel.flat[indices] = True
        if np.any(sel & ~masks[-1]):
            raise ValueError("missing marked ancestor")
        masks.append(sel.repeat(2, 0).repeat(2, 1))
        spaces.append(space(masks, side))
        ops.append(step(*spaces[-2:], len(sel)))
    return masks, spaces, ops


def leaves(masks):
    for level, area in enumerate(masks):
        live = area.copy()
        if level + 1 < len(masks):
            live &= ~masks[level + 1][::2, ::2]
        for i, j in np.argwhere(live):
            yield level, i, j


def cardinal(n, t, cells=None):
    # One row of nine tensor products and their section derivatives per point.
    ij = np.minimum((t * n).astype(int), n - 1) if cells is None else cells
    a, b = (n * t - ij).T

    def f(x):
        return np.array([0.5 * (1 - x) ** 2, 0.5 + x - x * x, 0.5 * x * x]).T

    def d(x):
        return n * np.array([x - 1, 1 - 2 * x, x]).T

    def outer(u, v):
        return (u[:, :, None] * v[:, None, :]).reshape(len(t), 9)

    ids = (ij[:, 0] * (n + 2) + ij[:, 1])[:, None] + (
        np.arange(3)[:, None] * (n + 2) + np.arange(3)
    ).ravel()
    return ids, np.stack(
        [outer(f(a), f(b)), outer(d(a), f(b)), outer(f(a), d(b))], axis=1
    )


def section(T, n, t, cells=None):
    ids, basis = cardinal(n, t, cells)
    rows = T[ids.ravel()]
    cols = np.unique(rows.indices)
    dense = rows[:, cols].toarray().reshape(len(t), 9, len(cols))
    return cols, basis @ dense


def seam_check(T, n):
    # Check every internal fine-grid line, including level transitions,
    # using three distinct positions per polynomial piece on both sides.
    worst = 0.0
    for k in (0, 1):
        pts = np.array(
            [
                (i, j + r)
                for i in range(1, n)
                for j in range(n)
                for r in (0.125, 0.5, 0.875)
            ]
        )[:, :: 1 - 2 * k]
        right = pts.astype(int)
        left = right.copy()
        left[:, k] -= 1

        def one(ij):
            idx, A = cardinal(n, pts / n, ij)
            return [
                sparse.csr_matrix(
                    (v.ravel(), idx.ravel(), np.arange(0, 9 * len(v) + 1, 9)),
                    shape=(len(v), T.shape[0]),
                )
                @ T
                for v in A.transpose(1, 0, 2)
            ]

        for a, b in zip(one(right), one(left)):
            worst = max(worst, np.max(abs((a - b).data), initial=0.0))
    if worst > 1e-10:
        raise ValueError("leaf jets")
    return worst


def audit():
    config = records()
    n = config["n"]
    counts = np.zeros(3, int)
    worst = 0.0
    truncated = 0
    for i, j, s, sel in config["pairs"]:
        masks, spaces, ops = hierarchy(n, s, sel, 2)
        for level, (labels, T) in enumerate(spaces):
            counts[level] += len(labels)
            if np.linalg.matrix_rank(T.toarray()) != len(labels):
                raise ValueError("rank")
            worst = max(worst, seam_check(T, n * 2**level))
            if level:
                P = ops[level - 1]
                older = {p for p in spaces[level - 1][0]}
                same = [p in older for p in labels]
                keep = {p for p in labels if p in older}
                truncated += sum(
                    p in keep and bool(P[np.logical_not(same), k].nnz)
                    for k, p in enumerate(spaces[level - 1][0])
                )
    if not truncated:
        raise ValueError("no truncation")
    print(
        "section counts",
        counts,
        "retained truncated columns across steps",
        truncated,
        "internal seam jet",
        worst,
    )


if __name__ == "__main__":
    audit()
