"""Positive extraction with shared C0 sites and compatible C1 strings."""

import numpy as np
from scipy import sparse
from cubic_net import side, need


def stencil(cells, xyz, pair):
    a, b, o, _ = pair
    f = side(cells, a)
    left = side(cells, a, 1)
    right = side(cells, b, 1, o)
    d = xyz[right] - xyz[left]
    x = xyz[f] - xyz[left]
    den = np.vdot(d, d)
    if not den:
        return None
    t = np.vdot(x, d) / den
    if not 0 < t < 1 or np.any(
        np.linalg.norm(x - t * d, axis=1)
        > 1e-9 * np.minimum(np.linalg.norm(x, axis=1), np.linalg.norm(d - x, axis=1))
    ):
        return None
    # Separable weights: first derivatives on each side get a constant
    # multiplier w_adjacent / w_face, absorbed by the change of chart.
    return [
        (v, min(i, j), max(i, j), t if i < j else 1 - t)
        for v, i, j in zip(f, left, right)
    ]


def strings(cells, pairs, xyz, locked):
    proposals = {
        h: row for h, pair in enumerate(pairs) if (row := stencil(cells, xyz, pair))
    }
    # One transverse C1 string per eliminated site. Keep intersecting
    # strings if both give the same stencil after substitution.
    assigned = {}
    selected = set()
    for h in proposals:
        rows = proposals[h]
        if any(p in locked for row in rows for p in row[:3]):
            continue
        if all(
            v not in assigned
            or (assigned[v][:2] == (i, j) and abs(assigned[v][2] - t) < 1e-10)
            for v, i, j, t in rows
        ):
            for v, i, j, t in rows:
                assigned.setdefault(v, (i, j, t))
            selected.add(h)
    free = np.setdiff1d(np.arange(len(xyz)), list(assigned))
    cache = {p: {n: 1.0} for n, p in enumerate(free)}

    def expand(v):
        if v not in cache:
            cache[v] = None
            i, j, t = assigned[v]
            row = {}
            for p, w in [(i, 1 - t), (j, t)]:
                for col, x in expand(p).items():
                    row[col] = row.get(col, 0) + w * x
            cache[v] = row
        need(cache[v] is not None, "cyclic extraction")
        return cache[v]

    rr, cc, vv = zip(
        *((p, j, w) for p in range(len(xyz)) for j, w in expand(p).items())
    )
    E = sparse.csr_matrix((vv, (rr, cc)), shape=(len(xyz), len(free)))
    need(E.data.min() > 0 and abs(E.sum(1).A.ravel() - 1).max() < 1e-12, "partition")
    need(
        abs(E @ xyz[free] - xyz).max() < 1e-11 * np.ptp(xyz, axis=0).max(),
        "lost geometry",
    )
    for h, rows in proposals.items():
        if h in selected:
            continue
        f, i, j, t = map(np.array, zip(*rows))
        if (
            abs(E[f] - sparse.diags(1 - t) @ E[i] - sparse.diags(t) @ E[j]).max()
            < 1e-10
        ):
            selected.add(h)
    return E, xyz[free], selected, len(proposals)
