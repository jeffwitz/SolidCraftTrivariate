"""Sparse rational elimination on tensor-product physical Hermite jets."""

import json
from functools import lru_cache
from itertools import product
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from sympy import QQ, Matrix
from domain import data
from ring_elastic import Patch
from chart import R, axes


@lru_cache(None)
def hermite(a, b, x, d):
    h = b - a
    u = (x - a) / h
    if d:
        return (
            6 * u * (u - 1) / h,
            (1 - u) * (1 - 3 * u),
            6 * u * (1 - u) / h,
            u * (3 * u - 2),
        )
    return (
        (1 - u) ** 2 * (1 + 2 * u),
        h * u * (1 - u) ** 2,
        u * u * (3 - 2 * u),
        h * u * u * (u - 1),
    )


def compact(patch, rows, clamp):
    # All selected columns have one and the same polynomial across the
    # core separator. Verify them on the actual, unchanged CAD split too.
    cols = [
        {patch.inner.ids.get(k, k): p for k, p in col.items() if p}
        for col in patch.columns[-8:]
    ]
    turn = patch.inner.turn
    high = {}
    for r, col in enumerate(cols):
        if set(col).intersection(clamp):
            raise ValueError("clamp support")
        for i, j, k, h in rows:
            diff = col.get(i, R.zero) - col.get(j, R.zero)
            if not diff:
                continue
            f = (
                sum((t * row[k] for t, row in zip(axes, turn.triad)), R.zero)
                + turn.origin[k]
                - h
            )
            if k < 0 or diff.rem(f**2):
                raise ValueError(("compact jet", r, i, j, k))
        for i, p in col.items():
            for e, c in p.items():
                if max(e) > 3:
                    high.setdefault((i, e), [0] * len(cols))[r] = c
    if np.count_nonzero(np.array(turn.triad, dtype=float)) != 3:
        raise ValueError("nonaxial frame")
    pivots = Matrix(list(high.values())).rref()[1]
    if pivots != (0, 1, 2, 3) or any(row[4:] != [0] * 4 for row in high.values()):
        raise ValueError("unexpected compact rank")
    print("independent over Q3:", pivots, flush=True)
    return cols[:4]


def groups(cells, rows, clamp):
    n = len(cells)
    edges = [(i, j) for i, j, k, h in rows if k < 0]
    graph = coo_matrix((np.ones(len(edges)), tuple(zip(*edges))), shape=(n, n))
    count, labels = connected_components(graph, directed=False)
    planes = sorted(
        {
            (min(labels[i], labels[j]), max(labels[i], labels[j]), k, h)
            for i, j, k, h in rows
            if k >= 0 and labels[i] != labels[j]
        }
    )
    fixed = {labels[i] for i in clamp}
    ends = [[set() for _ in range(3)] for i in range(count)]
    for i, j, k, h in planes:
        ends[i][k].add(h)
        ends[j][k].add(h)
    for i in fixed:
        ends[i][2].add(QQ.zero)
    for i, row in enumerate(ends):
        net = np.vstack([cells[j]["field_xyz"] for j in np.flatnonzero(labels == i)])
        for k, ss in enumerate(row):
            # Unconstrained interpolation nodes change coordinates only.
            if len(ss) < 2:
                for x in sorted(
                    [net[:, k].min(), net[:, k].max()],
                    key=lambda x: -min([abs(x - float(h)) for h in ss] or [0]),
                ):
                    ss.add(QQ(str(x)))
                    if len(ss) == 2:
                        break
            row[k] = (min(ss), max(ss))
    return labels, planes, fixed, ends


def trace(ends, i, k, h, derivative):
    """32 value and derivative coefficients (16 for the support)."""
    nodes = [[(a, 0), (a, 1), (b, 0), (b, 1)] for a, b in ends[i]]
    nodes[k] = [(h, d) for d in range(1 + derivative)]
    return product(*nodes)


def stencil(ends, j, point):
    factors = []
    for (a, b), (x, d) in zip(ends[j], point):
        factors.append([(r, w) for r, w in enumerate(hermite(a, b, x, d)) if w])
    return {
        64 * int(j) + 16 * i + 4 * m + k: a * b * c
        for (i, a), (m, b), (k, c) in product(*factors)
    }


def equations(ends, planes, fixed):
    for i in sorted(fixed):
        for p in trace(ends, i, 2, QQ.zero, False):
            yield stencil(ends, i, p)
    for i, j, k, h in planes:
        for p in trace(ends, i, k, h, True):
            row = stencil(ends, i, p)
            row.update({s: -v for s, v in stencil(ends, j, p).items()})
            yield row


def axpy(row, f, other):
    for k, v in other.items():
        new = row.get(k, QQ.zero) + f * v
        if new:
            row[k] = new
        else:
            row.pop(k, None)


def eliminate(n, rows):
    pivots = {}
    priority = {}
    for row in rows:
        while row:
            p = min((k for k in row if k in pivots), key=priority.get, default=None)
            if p is None:
                break
            axpy(row, row.pop(p), pivots[p])
        if not row:
            continue
        p = max(row, key=lambda k: abs(row[k]))
        v = -row.pop(p)
        priority[p] = len(pivots)
        pivots[p] = {k: b / v for k, b in row.items()}
    free = [i for i in range(n) if i not in pivots]
    null = {k: {i: QQ.one} for i, k in enumerate(free)}
    for p, row in reversed(pivots.items()):
        out = {}
        for k, w in row.items():
            axpy(out, w, null[k])
        null[p] = out
    return free, null


def audit(ends, planes, fixed, free, null):
    for row in equations(ends, planes, fixed):
        out = {}
        for k, w in row.items():
            axpy(out, w, null[k])
        if out:
            raise ValueError("nonzero jet residual")
    # Evaluate all ten physical P2 monomials at every local Hermite jet.
    # For the free space, only those vanishing on the clamp may survive.
    p2 = [e for e in product(range(3), repeat=3) if sum(e) <= 2 and (not fixed or e[2])]
    vals = []
    for row in ends:
        nodes = [[(a, 0), (a, 1), (b, 0), (b, 1)] for a, b in row]
        for p in product(*nodes):
            vals.append(
                [
                    np.prod(
                        [
                            x**r if not d else (r * x ** (r - 1) if r else QQ.zero)
                            for (x, d), r in zip(p, e)
                        ],
                        dtype=object,
                    )
                    for e in p2
                ]
            )
    for i, row in null.items():
        for j, y in enumerate(vals[i]):
            if sum(w * vals[free[k]][j] for k, w in row.items()) != y:
                raise ValueError("lost reproduction")
    print(
        "exact reproduction",
        len(p2),
        "modes, dimension",
        len(free),
        "max jet width",
        max(map(len, null.values())),
        flush=True,
    )


def extract():
    b, cs, _ = data()
    patch = Patch(b, cs, 16)
    pairs, base = json.loads(Path("planes.json").read_text())
    rows = [(i, j, k, QQ(h)) for i, j, k, h in pairs]
    clamp = {i for i, k, h in base}
    cols = compact(patch, rows, clamp)
    labels, planes, fixed, ends = groups(cs, rows, clamp)
    print("groups", len(ends), "cuts", len(planes), flush=True)
    for fix in [set(), fixed]:
        free, null = eliminate(64 * len(ends), equations(ends, planes, fix))
        print("free", len(free), flush=True)
        audit(ends, planes, fix, free, null)
    rr, cc, vv = zip(
        *((i, j, float(v)) for i, row in null.items() for j, v in row.items())
    )
    np.savez(
        "space",
        labels=labels,
        ends=np.array(ends, float),
        rr=rr,
        cc=cc,
        vv=vv,
        n=len(free),
    )
    return patch, cols


if __name__ == "__main__":
    extract()
