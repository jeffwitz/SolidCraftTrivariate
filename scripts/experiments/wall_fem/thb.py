"""Local physical corrections. Common nonuniform knot extension of the dyadic spaces."""

from itertools import product
import numpy as np
import scipy.sparse as sp
from scipy.interpolate import BSpline

R = [6, 4, 2, 1]
H = [2, 1, 0.5, 0.25]
U = np.unique(np.concatenate([np.arange(-r, r + h, h) for h, r in zip(H, R)]))


def spline(knots):
    t = np.r_[knots[0], knots[0], knots, knots[-1], knots[-1]]
    return BSpline(t, np.eye(len(t) - 3), 2)


W = spline(U)
Y = spline(np.linspace(-25, 23, 5))
ny = len(Y.c)


def patch(L):
    # Start with supported level-0 cardinal functions and truncate each
    # coarse function at each finer level via exact quadratic subdivision.
    a = np.eye(len(W.c))
    weights = rem = None
    for lev in range(L + 1):
        h, r = H[lev], R[lev]
        b = spline(np.arange(-r, r + h, h))
        for k in U[(U > -r) & (U < r)]:
            if k not in b.t:
                b = b.insert_knot(k)
        off = int(np.searchsorted(U, -r))
        block = np.zeros((len(a), len(b.c[0]) - 4))
        block[off : off + len(b.c)] = b.c[:, 2:-2]
        mask = np.kron(block, block)
        ids = np.flatnonzero(mask.any(axis=1))
        assert len(ids)
        if lev == 0:
            mat = mask
        else:
            # In the previous level's uniform basis, dyadic children fully
            # supported in the refined square must be removed. Earlier cuts
            # are nested. Use a refinement dictionary for the coefficients.
            mat -= mask @ weights
            mat = np.c_[mat, mask]
        if lev == L:
            break
        next_range = range(
            -int(R[lev + 1] / H[lev + 1]), int(R[lev + 1] / H[lev + 1]) - 2
        )
        prev_range = range(-int(r / h), int(r / h) - 2)
        level = (
            np.eye(len(prev_range) ** 2)
            if not lev
            else np.c_[rem, np.eye(len(prev_range) ** 2)]
        )

        def refine(i, j):
            t = j - 2 * i
            return (1, 3, 3, 1)[t] / 4 if 0 <= t < 4 else 0

        # Instead maintain sparse expansions for all live functions.
        if lev == 0:
            live = {k: row for k, row in zip(product(prev_range, repeat=2), level)}
        else:
            live = {
                k: np.r_[v, np.zeros(len(prev_range) ** 2)] for k, v in live.items()
            }
            live.update(dict(zip(product(prev_range, repeat=2), level)))
        children = {}
        for (i, j), v in live.items():
            if not np.any(v):
                continue
            for u, w in product(range(2 * i, 2 * i + 4), range(2 * j, 2 * j + 4)):
                if (
                    (u + 3) * H[lev + 1] <= -R[lev + 1]
                    or u * H[lev + 1] >= R[lev + 1]
                    or (w + 3) * H[lev + 1] <= -R[lev + 1]
                    or w * H[lev + 1] >= R[lev + 1]
                ):
                    continue
                children.setdefault((u, w), np.zeros(mat.shape[1]))[:] += (
                    refine(i, u) * refine(j, w) * v
                )
        weights = np.stack(
            [
                children.pop(k, np.zeros(mat.shape[1]))
                for k in product(next_range, repeat=2)
            ]
        )
        live = children
        rem = np.zeros((len(next_range) ** 2, mat.shape[1]))
    assert mat.min() >= 0 and mat.sum(axis=1).max() <= 1
    return sp.kron(
        sp.csr_matrix(mat[:, mat.max(axis=0) > 1e-14]), sp.eye(ny), format="csr"
    )


def local(bs, x):
    i = np.searchsorted(bs.t, x, side="right").clip(3, len(bs.c)) - 3
    j = i[:, None] + np.arange(3)
    t = bs.t[j]
    a = bs.t[j + 1]
    b = bs.t[j + 2]
    c = bs.t[j + 3]

    def div(x, y):
        return np.divide(x, y, out=np.zeros_like(x), where=y != 0)

    z = np.minimum(x[:, None], np.nextafter(bs.t[-1], -np.inf))
    u = div(z - t, a - t)
    v = div(z - a, b - a)
    w = div(c - z, c - b)
    f = np.where(z < a, u, np.where(z < b, 1 - v, 0))
    g = np.where(z < a, 0, np.where(z < b, v, w))
    f = div(f, b - t)
    g = div(g, c - a)
    return j, (z - t) * f + (c - z) * g, 2 * (f - g)


N = len(W.c) ** 2 * ny


def physical(x, tip):
    i, u, p = local(W, x[:, 0] - tip[0])
    j, v, q = local(W, x[:, 2] - tip[1])
    k, w, r = local(Y, x[:, 1])
    ids = (
        (i[:, :, None] * len(W.c) + j[:, None, :])[:, :, :, None] * ny
        + k[:, None, None, :]
    ).reshape(len(x), 27)

    def mul(a, b, c):
        return (
            (a[:, :, None] * b[:, None, :])[:, :, :, None] * c[:, None, None, :]
        ).reshape(len(x), 27)

    data = np.stack((mul(p, v, w), mul(u, v, r), mul(u, q, w)), axis=2)
    G = sp.csr_matrix(
        (
            data.ravel(),
            (ids[:, :, None] * 3 + np.arange(3)).ravel(),
            np.arange(len(x) + 1) * 81,
        ),
        shape=(len(x), N * 3),
    )
    return G, ids, mul(u, v, w)


def material(k):
    part = [[k[i::3, j::3] for j in range(3)] for i in range(3)]
    from elasticity import LAM, MU

    tr = sum(part[i][i] for i in range(3))
    return sum(
        sp.kron(
            LAM * part[i][j]
            + MU * part[j][i]
            + (MU * tr if i == j else sp.csr_matrix(tr.shape)),
            np.eye(3)[i, :, None] * np.eye(3)[j],
            format="csr",
        )
        for i, j in product(range(3), repeat=2)
    )
