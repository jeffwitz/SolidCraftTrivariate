"""Symmetric block assembly and refactorisation. No penalty or removed small supports."""

from functools import lru_cache, partial
from time import perf_counter
from pathlib import Path
import sys
import json
import resource
import numpy as np
from scipy import sparse
from sparse_spd import Cholesky
from space import load, marks, Space
from maps import LAM, MU, transforms, interpolant, tabulate, affine_control


@lru_cache(None)
def upper(n):
    return np.triu_indices(n)


def keys(ids, n):
    i, j = upper(len(ids))
    return ids[i].astype(np.int64) * n + ids[j]


def structure(s):
    # Block upper only. No replication of vector-valued triplets.
    rows = []
    for e in range(len(s.maps)):
        rows.extend(keys(k, s.n) for _, k, _ in transforms(s, e))
    return np.unique(np.concatenate(rows))


def gradient_product(g, w):
    n = g.shape[1]
    r = g.reshape(len(w), 3 * n) * np.sqrt(w)[:, None]
    a = (r.T @ r).reshape(n, 3, n, 3).transpose(0, 2, 1, 3)
    i, j = upper(n)
    return a[i, j]


def isotropic(b, lame):
    lam, mu = lame
    return lam * b + mu * (
        b.swapaxes(-1, -2) + np.trace(b, axis1=-2, axis2=-1)[:, None, None] * np.eye(3)
    )


def element(g, w, lame=(LAM, MU)):
    return isotropic(gradient_product(g, w), lame)


def volume_part(net, c, n, sub, q, t, xy):
    g, w = tabulate(net, c, n, sub, q, t)
    if np.max(abs(g.sum(axis=1))) > 1e-8:
        raise ArithmeticError("lost constant")
    err = np.max(abs(xy.T @ g - np.eye(3)))
    return gradient_product(g, w), w.sum(), err


def surface_part(net, c, n, sub, q, t, side):
    b, a = tabulate(net, c, n, sub, q, t, side)
    return a @ b, a.sum()


def assemble(s, q, *, lame=(LAM, MU), traction=None, cache=None):
    xy = affine_control(s)
    plan = None
    if cache is None:
        keys0 = structure(s)
        data = np.zeros((len(keys0), 3, 3))
        volume = grad_err = 0.0
    else:
        from shared_assembly import Plan

        plan = Plan(cache, s, xy, q, lame)
        keys0, data = plan.keys, plan.data
        volume, grad_err = plan.volume, plan.error
    print("scalar upper blocks", len(keys0), flush=True)
    rhs = np.zeros((s.n, 3))
    area = 0.0
    span = 0
    for e, net in enumerate(s.mesh.nets):
        n = 2 ** int(s.levels[e])
        top = [side for side, k in s.mesh.tags[e].items() if k == "top"]
        if plan and plan.stats["stiffness"] and not top:
            span += n**3
            continue
        c = interpolant(net)
        for sub, ids, t in transforms(s, e):
            if not plan or not plan.stats["stiffness"]:
                if plan:
                    row = plan.indices(ids, s.n)
                    b, dv, err = plan.product(
                        span,
                        len(row),
                        partial(volume_part, net, c, n, sub, q, t, xy[ids]),
                    )
                else:
                    row = np.searchsorted(keys0, keys(ids, s.n))
                    b, dv, err = volume_part(net, c, n, sub, q, t, xy[ids])
                grad_err = max(grad_err, err)
                volume += dv
                data[row] += isotropic(b, lame)
            for side in top:
                if sub[side[0]] == side[1] * (n - 1):
                    if plan:
                        weights, da = plan.surface(
                            span,
                            side,
                            len(ids),
                            partial(surface_part, net, c, n, sub, q, t, side),
                        )
                    else:
                        weights, da = surface_part(net, c, n, sub, q, t, side)
                    if traction is None:
                        rhs[ids, 2] -= weights
                    else:
                        rhs[ids] += np.outer(weights, traction)
                    area += da
            span += 1
    if grad_err >= 1e-8:
        raise ArithmeticError(("affine modes", grad_err))
    row, col = np.divmod(keys0, s.n)
    starts = np.r_[0, np.bincount(row, minlength=s.n).cumsum()].astype(np.int32)
    k = sparse.bsr_matrix((data, col.astype(np.int32), starts), shape=(3 * s.n,) * 2)
    assert np.array_equal(k.indices[starts[:-1]], np.arange(s.n))
    audit = dict(area=area, volume=volume, affine_max=grad_err)
    if plan:
        audit["reuse"] = plan.finish(volume, grad_err)
    return k, rhs, audit


def components(k, s):
    # Expand only free upper blocks to upper CSR, no full symmetric copy.
    ii = k.indices
    start = k.indptr
    renum = np.cumsum(s.free, dtype=np.int32) - 1
    cols = np.where(s.free[ii], renum[ii], -1)
    idx = np.flatnonzero(s.free)
    count = np.add.reduceat((cols >= 0).astype(np.int32), start[:-1])[idx]
    ptr = np.r_[0, (3 * count[:, None] - np.arange(3)).ravel().cumsum()].astype(
        np.int32
    )
    a = np.empty(ptr[-1])
    j = np.empty(ptr[-1], np.int32)
    for p in range(0, len(idx), 2048):
        rows = idx[p : p + 2048]
        v = np.repeat(rows, np.diff(start)[rows])
        sub = np.repeat(
            s.free[rows[0] : rows[-1] + 1], np.diff(start)[rows[0] : rows[-1] + 1]
        )
        w = np.flatnonzero(sub) + start[rows[0]]
        choose = cols[w] >= 0
        w = w[choose]
        v = v[choose]
        rep = np.cumsum(count[p : p + len(rows)]) - count[p : p + len(rows)]
        offset = 3 * (np.arange(len(w)) - np.repeat(rep, count[p : p + len(rows)]))
        for r in range(3):
            m = 3 * renum[v] + r
            for c in range(3):
                where = ptr[m] + offset + c - r
                sel = (offset > 0) | (c >= r)
                j[where[sel]] = 3 * cols[w[sel]] + c
                a[where[sel]] = k.data[w[sel], r, c]
    return sparse.csr_matrix((a, j, ptr), shape=(s.nfree,) * 2)


def apply(k, u):
    d = k.data[k.indptr[:-1]]
    z = u.ravel()
    return (k @ z + k.T @ z).reshape(-1, 3) - np.einsum("nji,nj->ni", d, u)


def solve(s, q, *, lame=(LAM, MU), traction=None, cache=None):
    if s.nfree > 450000:
        raise ValueError("DOF budget")
    start = perf_counter()
    k, rhs, result = assemble(s, q, lame=lame, traction=traction, cache=cache)
    a = components(k, s)
    f = rhs[s.free].ravel()
    fac = Cholesky()
    factor = perf_counter()
    print("assembly", factor - start, result, "factor", a.shape, a.nnz, flush=True)
    u = np.zeros_like(rhs)
    try:
        fac.factorize(a)
        u[s.free] = fac.solve(f).reshape(-1, 3)
    finally:
        fac.close()
    finish = perf_counter()
    defect = apply(k, u) - rhs
    r = defect[~s.free].sum(0)
    total = rhs.sum(0)
    result.update(
        free=s.nfree,
        spans=s.spans,
        counts=s.counts,
        truncated=s.truncated,
        energy=float(0.5 * np.vdot(u, rhs)),
        force=total.tolist(),
        reaction=r.tolist(),
        imbalance=float(np.linalg.norm(r + total) / np.linalg.norm(total)),
        residual=float(np.linalg.norm(defect[s.free]) / np.linalg.norm(f)),
        assembly_s=factor - start,
        factor_s=finish - factor,
        peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    return u, result


def run(level, q, root):
    start = perf_counter()
    mesh = load()
    levels = marks(mesh) * min(level, 1)
    if level == 2:
        ind = np.load(root / "indicator.npy")
        assert ind.shape == levels.shape and np.isfinite(ind).all()
        selected = np.flatnonzero(levels)
        chosen = selected[np.argsort(-ind[selected], kind="stable")[:160]]
        levels[chosen] = 2
    s = Space(mesh, levels)
    ready = perf_counter()
    print("space", s.n, s.nfree, s.counts, s.spans, ready - start, flush=True)
    u, res = solve(s, q)
    res.update(
        level=level, order=q, prep_s=ready - start, elapsed_s=perf_counter() - start
    )
    tag = root / f"L{level}q{q}"
    print(res, flush=True)
    np.savez_compressed(tag.with_suffix(".npz"), u=u, levels=levels)
    tag.with_suffix(".json").write_text(
        json.dumps(res, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    run(int(sys.argv[1]), int(sys.argv[2]), Path(sys.argv[3]))
