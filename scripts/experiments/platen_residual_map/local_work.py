"""Collar contributions to each independent Q2 test; keep signed work."""

import sys
import numpy as np
import scipy.sparse as sp
from probes import ARMS, grid, fields, moduli
from material_intervals import quad, require
from carriers import Cartesian
from bands import Band
from wall_cut import cut_rule
from forms import pairs


def section(b, s, uv, w):
    out = np.zeros((3, 3, len(s[0].c) * len(s[2].c), len(b.active) * b.nr))
    for i in range(0, len(w), 2048):
        sl = slice(i, i + 2048)
        p, det, T = b.plane(*uv[sl].T)
        X, Z = [[sp.csr_matrix(a(x, k)) for k in (0, 1)] for a, x in zip(s[::2], p.T)]
        B = [pairs(X[k], Z[h]) for k, h in [(0, 0), (1, 0), (0, 1)]]
        for k, t in enumerate(T):
            v = sp.csr_matrix(t * (w[sl] * det)[:, None])
            for j, test in enumerate(B):
                a = (test.T @ v).tocoo()
                out[j, k, a.row, a.col] += a.data
    return out


def work(s, b, A, coef, mat):
    y = s[1]
    t = y.t[(y.t > b.y0) & (y.t < b.y1)]
    x, w = quad(np.r_[t, b.y0 + (b.y1 - b.y0) * b.y.t], 4)
    L = {(i, j): y(x, i).T @ (w[:, None] * b.depth(x, j)) for i, j in np.ndindex(2, 2)}
    lam, mu = moduli(mat)
    v = coef.reshape(-1, b.shape[-1], 3)
    result = np.zeros((A.shape[2], len(y.c), 3))
    for i, j in np.ndindex(3, 3):
        a = A[(1, 0, 2)[i], (1, 0, 2)[j]]
        g = np.einsum("pi,ikc,yk->pyc", a, v, L[i == 1, j == 1], optimize=True)
        result[:, :, i] += lam * g[:, :, j]
        result[:, :, j] += mu * g[:, :, i]
        if i == j:
            result += mu * g
    return result


def main(q):
    d, mat, t, stage, s = grid()
    _, coefs = fields(stage, q)
    for arm, kind in [("offset", Band), ("cart", Cartesian)]:
        v = coefs[ARMS.index(arm)]
        total = 0
        for clear in (False, True):
            b = kind(d, clear)
            uv, w = cut_rule(b, q, t)
            A = section(b, s, uv, w)
            total = total + work(s, b, A, v[: b.n], mat)
            v = v[b.n :]
            print("local", arm, q, clear, np.linalg.norm(total), flush=True)
        require(not len(v), "unexpected band size")
        np.save(f"local-{arm}{q}", total)


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        main(int(arg))
