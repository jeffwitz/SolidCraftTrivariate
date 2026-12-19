"""Integrate the original fitted sleeves against the finest THB extraction."""

import sys
from time import perf_counter
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from material_intervals import inputs, quad
from ladder import ladder
from bands import Band, combine
from forms import pairs


def rule(knots, q):
    edges = np.unique(knots)
    t = np.linspace(edges[:-1], edges[1:], 4).ravel()
    return quad(t, 2 * q)


def tensor_rule(b, q):
    u, w = rule(b.u.t, q)
    v, r = rule(b.r.t[b.r.t <= b.end], q)
    uv = np.array(np.meshgrid(u, v, indexing="ij")).reshape(2, -1).T
    W = np.outer(w, r).ravel()
    return uv, W


def plane(b, s, E, q, section_rule=tensor_rule):
    uv, W = section_rule(b, q)
    n = len(b.active) * b.nr
    A = np.zeros((E.shape[1], n, 3, 3))
    C = np.zeros((n, n, 3, 3))
    for i in range(0, len(W), 1024):
        sl = slice(i, i + 1024)
        p, det, T = b.plane(*uv[sl].T)
        X, Z = [[sp.csr_matrix(a(x, k)) for k in (0, 1)] for a, x in zip(s[::2], p.T)]
        B = [(pairs(X[k], Z[h]) @ E).T for k, h in [(0, 0), (1, 0), (0, 1)]]
        for k, t in enumerate(T):
            wt = (det * W[sl])[:, None] * t
            for j in range(3):
                A[:, :, j, k] += B[j] @ wt
                C[:, :, j, k] += T[j].T @ wt
    return A, C


def build(q, stage=None, section_rule=tensor_rule):
    start = perf_counter()
    d, j = inputs()
    s, E, *_ = ladder(d)[-1] if stage is None else stage
    cross, inside = [], []
    for clear in (False, True):
        b = Band(d, clear)
        A, C = plane(b, s, E, q, section_rule)
        # Projected plane is already indexed by a single XZ row, so no
        # XYZ permutation. Append Y using the same product as the local form.
        from types import SimpleNamespace

        layout = (SimpleNamespace(c=range(E.shape[1])), s[1], SimpleNamespace(c=[0]))
        cross.append(combine(b, layout, A, j["material"], True))
        inside.append(combine(b, s, C, j["material"], False))
        print(q, clear, cross[-1].shape, perf_counter() - start, flush=True)
    B = sp.hstack(cross, format="csr")
    C = sp.block_diag(inside, format="csr")
    sp.save_npz("B" + str(q), B, compressed=False)
    sp.save_npz("C" + str(q), (C + C.T) * 0.5, compressed=False)
    Path(f"couple{q}.txt").write_text(str(perf_counter() - start))


if __name__ == "__main__":
    for q in sys.argv[1:]:
        build(int(q))
