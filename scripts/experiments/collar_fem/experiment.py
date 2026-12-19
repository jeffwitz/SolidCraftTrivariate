"""Full part solve. No access to P5 or probe data."""

from pathlib import Path
import sys
from types import SimpleNamespace
import numpy as np
import scipy.sparse as sp
from elasticity import E, vec
from solve import assemble
from sparse_spd import Cholesky
import domain_fit as domain
import coupling


def bulk(base, level, q):
    m, rm, ties, s, j, depth = base
    rear, nodes, charts = domain.retained(m, rm, level)
    front = domain.collar(s, j, depth, level == 2)
    print("network", level, len(nodes), len(front.nodes), len(front.parts), flush=True)
    A, ca, fa, va, ea = assemble(
        rear, nodes, [p for ch in charts for p in ch.values()], q, charts
    )
    caps = [[(1, 1, False)] if k in front.clamp else [] for k in front.parts]
    B, cb, fb, vb, eb = assemble(
        SimpleNamespace(caps=caps),
        front.nodes,
        list(front.parts.values()),
        q,
        [{(0, 0, 0): p} for p in front.parts.values()],
    )
    assert ca.any() and cb.any() and max(ea, eb) < 1e-6
    print("assembled", q, va, vb, ea, eb, flush=True)
    data = dict(
        volume=va + vb,
        area=-fa.sum(),
        affine=max(ea, eb),
        rear=len(nodes),
        spans=sum(map(len, charts)) + len(front.parts),
    )
    return (
        sp.block_diag([A, B], format="csr"),
        np.r_[ca, cb],
        np.r_[fa, fb],
        data,
        charts,
        front,
    )


def system(base, level, q, surface):
    K, clamp, f, data, charts, front = bulk(base, level, q)
    depth = base[-1]
    P, match, area = coupling.penalty(base[2], charts, front, data["rear"], surface)
    return (
        K,
        P * (E / float(depth[1] - depth[0])),
        clamp,
        f,
        dict(data, match=match, tie_area=area),
    )


def solve(K, P, clamp, f, data, factor, path, consistency=None):
    free = vec(np.flatnonzero(~clamp))
    g = f[free]
    L = K + factor * P
    if consistency is not None:
        L = L + consistency
    A = L[free][:, free].tocsr()
    A.eliminate_zeros()
    scale = 1 / np.sqrt(A.diagonal())
    upper = sp.triu(A, format="csr")
    upper.sort_indices()
    upper.data *= np.repeat(scale, np.diff(upper.indptr)) * scale[upper.indices]
    ch = Cholesky()
    try:
        ch.factorize(upper)
        v = scale * ch.solve(g * scale)
        for _ in range(2):
            v += scale * ch.solve((g - A @ v) * scale)
    finally:
        ch.close()
    u = np.zeros_like(f)
    u[free] = v
    R = (L @ u - f).reshape(-1, 3)[clamp].sum(0)
    extra = dict(
        energy=v @ g / 2,
        bulk=u @ (K @ u) / 2,
        tie_energy=factor * (u @ (P @ u)) / 2,
        free=len(free),
        residual=np.linalg.norm(g - A @ v) / np.linalg.norm(g),
        imbalance=np.linalg.norm(R + f.reshape(-1, 3).sum(0)) / abs(f.sum()),
    )
    if consistency is not None:
        extra["consistency"] = u @ (consistency @ u) / 2
        extra["stabilization"] = extra["tie_energy"]
        extra["tie_energy"] += extra["consistency"]
    print(path, extra, flush=True)
    np.savez(path, **data, **extra, u=u.reshape(-1, 3))


def prepare():
    m, rm, ties, s, depth = domain.bridge()
    s, j = domain.compatible(s)
    print(
        "strip",
        len(rm),
        len(ties),
        len(s.spans),
        depth,
        "released",
        sum(a is None for a, b in j),
        flush=True,
    )
    return m, rm, ties, s, j, depth


runs = [(1, 6, 14, [500]), (2, 6, 14, [500]), (2, 9, 20, [500, 5000])]

if __name__ == "__main__":
    target = Path(sys.argv[1])
    target.mkdir(parents=True, exist_ok=True)
    base = prepare()
    for level, q, surface, factors in runs:
        system_data = None
        for factor in factors:
            path = target / f"{level}-{q}-{factor}.npz"
            if not path.exists():
                if system_data is None:
                    system_data = system(base, level, q, surface)
                solve(*system_data, factor, path)
