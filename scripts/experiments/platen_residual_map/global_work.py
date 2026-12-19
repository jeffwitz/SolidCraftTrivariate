"""Mixed Q2 interval moments for independent test work, without a test solve."""

import sys
from types import SimpleNamespace
import numpy as np
import scipy.sparse as sp
from scipy.optimize import brentq
from probes import ARMS, grid, fields, moduli, identity
from material_intervals import quad, require
from forms import pairs, top_integrals
from solve import upper_trace
from native_domain import integration
from ladder import greville


def intervals(t, s, trial, q):
    overlay = [SimpleNamespace(t=np.union1d(a.t, b.t)) for a, b in zip(s, trial)]
    # Also split the round wherever an inset boundary or height meets a knot.
    d = t.physical
    ts = list(np.linspace(0, 1, 5))
    events = []
    for (a, b), c in zip(d.box[:2], overlay[:2]):
        events.extend(c.t - a)
        events.extend(b - c.t)
    for direction, levels in enumerate((events, overlay[2].t)):
        for h in np.unique(levels):

            def f(z):
                x = t.round(z)
                return x[direction] - h * x[-1]

            if f(0) * f(1) < 0:
                ts.append(brentq(f, 0, 1))

    def cap(order):
        z, w = quad(ts, order)
        a = t.round(z)
        g = t.round(z, 1)
        h = a[:, 1] / a[:, 2]
        return zip(a[:, 0] / a[:, 2], h, w * (g[:, 1] - h * g[:, 2]) / a[:, 2])

    t.cap_rule = cap
    D, L, _ = integration(t, overlay, q)
    mask = upper_trace(d, s, identity(s))
    area = top_integrals(s, identity(s), L)
    require(
        np.array_equal(mask, area > 0) and np.all(area[~mask] == 0), "platen mismatch"
    )
    return D, mask


class Mixed:
    def __init__(self, line, a, b):
        self.a = a
        self.b = b
        self.i, self.j = np.where(
            (a.t[:-3, None] < b.t[3:]) & (a.t[3:, None] > b.t[:-3])
        )
        self.line, self.index = np.unique(line, axis=0, return_inverse=True)
        self.cache = {}

    def table(self, i, j, diag):
        a, b = self.a, self.b
        ii, jj = self.i, self.j
        if diag:
            b = a
            ii = jj = np.arange(len(a.c))

        def product(x):
            return a(x, i)[:, ii] * b(x, j)[:, jj]

        lo, hi = self.line.T
        ok = lo < hi
        vals = np.empty((len(lo), len(ii)))
        vals[~ok] = product(lo[~ok])
        # Integrate each pair exactly on knot subspans, masking disjoint supports.
        t = np.unique(np.r_[lo[ok], hi[ok], a.t, b.t])
        x, w = quad(t, 3)
        v = (product(x) * w[:, None]).reshape(-1, 3, len(ii)).sum(1)
        F = np.vstack((np.zeros((1, len(ii))), np.cumsum(v, axis=0)))
        m = F[np.searchsorted(t, hi[ok])] - F[np.searchsorted(t, lo[ok])]
        touched = (lo[ok, None] < np.minimum(a.t[ii + 3], b.t[jj + 3])) & (
            hi[ok, None] > np.maximum(a.t[ii], b.t[jj])
        )
        vals[ok] = np.where(touched, m, 0.0)
        return sp.csr_matrix(vals)

    def get(self, i, j, diag, sl):
        key = (i, j, diag)
        if key not in self.cache:
            self.cache[key] = self.table(*key)
        return self.cache[key][self.index[sl]]


def volume(axes, D, i, j, diag=False):
    dims = [len(a.a.c) if diag else len(a.i) for a in axes]
    result = np.zeros((dims[0] * dims[2], dims[1]))
    for start in range(0, len(D), 2048):
        sl = slice(start, start + 2048)
        X, Y, Z = [a.get(k == i, k == j, diag, sl) for k, a in enumerate(axes)]
        X.data *= np.repeat(D[sl, 0], np.diff(X.indptr))
        A = pairs(X, Z)
        active, inv = np.unique(A.indices, return_inverse=True)
        A = sp.csr_matrix((A.data, inv, A.indptr), shape=(X.shape[0], len(active)))
        result[active] += A.T @ Y.toarray()
    return result


def mixed_op(axes, D, i, j):
    x, y, z = axes
    data = volume(axes, D, i, j)
    row, col = np.nonzero(data)
    k, r = divmod(row, len(z.i))

    def ids(name, attr):
        nx, ny, nz = [len(getattr(a, attr).c) for a in axes]
        return (
            (getattr(x, name)[k] * nz + getattr(z, name)[r]) * ny
            + getattr(y, name)[col],
            nx * ny * nz,
        )

    ii, n = ids("i", "a")
    jj, m = ids("j", "b")
    return sp.csr_matrix((data[row, col], (ii, jj)), shape=(n, m))


def calculate(q):
    _, mat, t, stage, s = grid()
    D, mask = intervals(t, s, stage[0], q)
    print("intervals", q, len(D), mask.sum(), flush=True)
    np.save(f"D{q}", D)
    axes = [Mixed(D[:, k : k + 2], a, b) for k, a, b in zip((1, 3, 5), s, stage[0])]
    lam, mu = moduli(mat)
    diag = np.stack([volume(axes, D, i, i, True) for i in range(3)], axis=-1)
    energy = mu * diag.sum(axis=-1, keepdims=True) + (lam + mu) * diag
    print("diag", energy.shape, energy.min(), energy.max(), flush=True)
    v = fields(stage, q)[0].reshape(-1, 3, len(ARMS))
    coords = np.stack(
        np.meshgrid(*(greville(stage[0][i]) for i in (0, 2, 1)), indexing="ij"), axis=-1
    ).reshape(-1, 3)[:, [0, 2, 1]]
    # Cross check stress-free translations and a rigid spin.
    v = np.concatenate(
        [
            v,
            np.ones_like(coords)[:, :, None],
            coords[:, [1, 0, 2], None] * np.array([1, -1, 0])[None, :, None],
        ],
        axis=-1,
    )
    work = np.zeros((len(mask), 3, v.shape[-1]))
    for i, j in np.ndindex(3, 3):
        G = mixed_op(axes, D, i, j)
        g = (G @ v.reshape(len(v), -1)).reshape(work.shape)
        work[:, i] += lam * g[:, j]
        work[:, j] += mu * g[:, i]
        if i == j:
            work += mu * g
        print(i, j, G.nnz, flush=True)
        del G
    print("rigid", abs(work[:, :, 3:]).max(), flush=True)
    require(abs(work[:, :, 3:]).max() < 1e-6, "rigid residual")
    np.savez(f"global{q}", work=work[:, :, :3], energy=energy.reshape(-1, 3), top=mask)


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        calculate(int(arg))
