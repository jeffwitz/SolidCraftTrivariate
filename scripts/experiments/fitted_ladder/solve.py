"""Finite ladder only. Full isotropic stiffness, volume quadrature on each span."""

import sys
import time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from model import quad, maps, shape, gradient
from elasticity import rule, elastic, flatten, vec
from sparse_spd import Cholesky
from space import Mesh, build


def symbolic(parts, n):
    ii = np.concatenate([ids.astype("i") for ids, _, _ in parts])
    jj = np.repeat(np.arange(len(parts), dtype="i"), [len(c) for _, c, _ in parts])
    G = sp.coo_matrix((np.ones(len(ii), bool), (ii, jj)), shape=(n, len(parts))).tocsr()
    H = (G @ G.T).tocsr()
    H.sort_indices()
    keys = H.indices + np.repeat(np.arange(n) * n, np.diff(H.indptr))
    return keys, H.indices, H.indptr


def boundary(h, c, idx, caps, clamp, F):
    for k, s, top in caps:
        trace = np.take(np.arange(64).reshape(4, 4, 4), 3 * s, axis=k).flatten()
        if not top:
            clamp[idx[c[trace].sum(0) > 0]] = True
        else:
            uv, sw = quad(16, 2)
            B = shape(np.insert(uv, k, s, axis=1), 64)
            x, J, w = maps(B, h)
            a, b = np.delete(J, k, axis=1).transpose(1, 0, 2)
            F[idx, 2] -= (sw * np.linalg.norm(np.cross(a, b), axis=1) / w[:, 0]) @ (
                B[:, 0] @ c
            )


def split_caps(m, charts):
    for face, chart in zip(m.caps, charts):
        for key in chart:
            yield [
                (k, s, top)
                for k, s, top in face
                if key[k] == s * max(p[k] for p in chart)
            ]


def assemble(m, nodes, parts, q, charts):
    n = len(nodes)
    clamp = np.zeros(n, bool)
    F = np.zeros((n, 3))
    keys, col, ptr = symbolic(parts, n)
    blocks = np.zeros((len(col), 3, 3))
    volume = 0.0
    defect = 0.0
    for (ids, c, h), caps in zip(parts, split_caps(m, charts), strict=True):
        assert np.all(h[:, 3] > 0) and len(ids) == len(np.unique(ids))
        B, W = rule(len(h), q)
        x, J, w = maps(B, h)
        det = np.linalg.det(J)
        assert det.min() > 0
        r = W * det
        volume += r.sum()
        g = gradient(B, J, w, c)
        xyz = nodes[ids, :3] / nodes[ids, 3:]
        defect = max(defect, abs(g @ (xyz - xyz[0]) - np.eye(3)).max())
        G = flatten(g)
        k = elastic(G.T @ (G * r[:, None]))
        ix = np.searchsorted(keys, ids[:, None] * n + ids[None, :])
        blocks[ix] += k.reshape(len(c), 3, len(c), 3).transpose(0, 2, 1, 3)
        boundary(h, c, ids, caps, clamp, F)
    return (
        sp.bsr_matrix((blocks, col, ptr), shape=(3 * n, 3 * n)),
        clamp,
        F.ravel(),
        volume,
        defect,
    )


def run(m, level, q, out):
    t = time.monotonic()
    nodes, charts = build(m, level)
    parts = [p for a in charts for p in a.values()]
    K, clamp, f, vol, defect = assemble(m, nodes, parts, q, charts)
    free = vec(np.flatnonzero(~clamp))
    g = f[free]
    assert len(g) <= 220000 and np.linalg.norm(g) > 0
    A = K.tocsr()[free][:, free]
    A.eliminate_zeros()
    diag = A.diagonal()
    scale = 1 / np.sqrt(diag)
    print(
        out.name,
        len(parts),
        len(free),
        "defect",
        defect,
        "area",
        -f.sum(),
        "vol",
        vol,
        "nnz",
        A.nnz,
        "assembly",
        time.monotonic() - t,
        flush=True,
    )
    upper = sp.triu(A, format="csr")
    upper.sort_indices()
    upper.data *= np.repeat(scale, np.diff(upper.indptr)) * scale[upper.indices]
    solver = Cholesky()
    try:
        solver.factorize(upper)
        v = scale * solver.solve(g * scale)
        for _ in range(2):
            v += scale * solver.solve((g - A @ v) * scale)
    finally:
        solver.close()
    u = np.zeros_like(f)
    u[free] = v
    R = (K @ u - f).reshape(-1, 3)[clamp].sum(0)
    resid = np.linalg.norm(A @ v - g) / np.linalg.norm(g)
    imb = np.linalg.norm(R + f.reshape(-1, 3).sum(0)) / abs(f.sum())
    energy = v @ g / 2
    print(
        "energy",
        energy,
        "resid",
        resid,
        "imb",
        imb,
        "total",
        time.monotonic() - t,
        flush=True,
    )
    np.savez(
        out,
        u=u.reshape(-1, 3),
        area=-f.sum(),
        volume=vol,
        free=len(free),
        energy=energy,
        residual=resid,
        imbalance=imb,
        affine=defect,
        diag_ratio=diag.max() / diag.min(),
        spans=len(parts),
    )


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    folder.mkdir(exist_ok=True)
    for name in sys.argv[2:]:
        mesh = Mesh(name)
        for level, q in [(0, 6), (1, 6), (2, 6), (3, 6), (3, 9)]:
            p = folder / f"{name}-{level}-{q}.npz"
            if not p.exists():
                run(mesh, level, q, p)
