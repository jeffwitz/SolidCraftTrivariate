"""Cartesian quadratic field; contract line products before forming elasticity."""

import numpy as np
from scipy import sparse as sp
from material_intervals import quad, require, domain


class Moments:
    def __init__(self, s, line):
        n = len(s.c)
        self.i, self.j = np.where(abs(np.arange(n)[:, None] - np.arange(n)) <= 2)
        pairs, self.index = np.unique(line, axis=0, return_inverse=True)
        x, pos = np.unique(pairs, return_inverse=True)
        left, right = pos.reshape(-1, 2).T
        # All interval endpoints can be split jointly; the products are quartic.
        t = np.unique(np.r_[x, s.t])
        z, w = quad(t, 3)
        loc = np.searchsorted(t, x)
        self.values = {}
        p = [s(x, d) for d in (0, 1)]
        b = [s(z, d) for d in (0, 1)]
        for a, c in np.ndindex(2, 2):
            v = p[a][:, self.i] * p[c][:, self.j]
            m = b[a][:, self.i] * b[c][:, self.j] * w[:, None]
            m = m.reshape(len(t) - 1, 3, -1).sum(1)
            prim = np.vstack((np.zeros((1, m.shape[1])), np.cumsum(m, axis=0)))[loc]
            self.values[a, c] = np.where(
                (left == right)[:, None], v[left], prim[right] - prim[left]
            )

    def get(self, d, h):
        return self.values[d, h][self.index]


def contract(parts, weight):
    # X is normally point evaluation; contract sparse rows with blocks of YZ.
    a, b, c = parts
    out = np.zeros((a.shape[1], b.shape[1] * c.shape[1]))
    for i in range(0, len(weight), 1024):
        s = slice(i, i + 1024)
        yz = (b[s, :, None] * c[s, None, :]).reshape(len(b[s]), -1)
        out += sp.csr_matrix((a[s] * weight[s, None]).T) @ yz
    return out.ravel()


def tensor_blocks(G, mat):
    nu = mat["poisson"]
    mu = mat["young_mpa"] / (2 * (1 + nu))
    blocks = (2 * mu * nu / (1 - 2 * nu)) * G + mu * G.swapaxes(1, 2)
    blocks[:, np.arange(3), np.arange(3)] += mu * np.trace(G, axis1=1, axis2=2)[:, None]
    return blocks


def make_blocks(row, col, blocks, n, m):
    keep = np.any(blocks != 0, axis=(1, 2))
    i = row[keep]
    j = col[keep]
    order = np.lexsort((j, i))
    ptr = np.r_[0, np.bincount(i, minlength=n).cumsum()]
    return sp.bsr_matrix(
        (blocks[keep][order], j[order], ptr), shape=(3 * n, 3 * m)
    ).tocsr()


def load(splines, L):
    x, y, z = [s.antiderivative() for s in splines]
    out = np.einsum(
        "pi,pj,pk,p->ijk",
        splines[0](L[:, 1]),
        y(L[:, 4]) - y(L[:, 3]),
        splines[2](L[:, 5]),
        L[:, 0],
        optimize=True,
    )
    return out.ravel()


def system(d, splines, mat, q):
    D, L, sizes = domain(d, splines, q)
    shape = tuple(len(s.c) for s in splines)
    n = np.prod(shape)
    M = [Moments(s, D[:, 1 + 2 * i : 3 + 2 * i]) for i, s in enumerate(splines)]
    print("quadrature", q, len(D), sizes, flush=True)

    def index(attr):
        return np.ravel_multi_index(
            np.ix_(*(getattr(m, attr) for m in M)), shape
        ).ravel()

    row, col = index("i"), index("j")
    trans = (
        np.arange(len(row))
        .reshape(*(len(m.i) for m in M))[np.ix_(*(np.lexsort((m.i, m.j)) for m in M))]
        .ravel()
    )
    require(np.array_equal(row[trans], col), "matrix symmetry")
    G = np.empty((len(row), 3, 3))
    for i, j in zip(*np.triu_indices(3)):
        v = contract([m.get(k == i, k == j) for k, m in enumerate(M)], D[:, 0])
        G[:, i, j] = v
        G[:, j, i] = v[trans]
    K = make_blocks(row, col, tensor_blocks(G, mat), n, n)
    return (K + K.T) * 0.5, load(splines, L), sizes
