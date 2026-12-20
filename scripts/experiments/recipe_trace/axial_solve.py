"""Whole-solid C5 mechanics on the unrefined matched 0, b and 1 fields."""

from pathlib import Path
from time import perf_counter
import resource
import sys
import json
import gc
import numpy as np
from scipy import sparse
from sparse_spd import Cholesky
from maps import nodes
from elastic import keys, element, components, apply
from travel import target
from axial import Body, Trial
from physical import params


def rule(tri, q, dim=3):
    p, w = nodes(q, dim)
    if tri:
        p = p.copy()
        p[:, 0] *= 1 - p[:, 1]
        w = w * (1 - p[:, 1])
    return p, w


def cell_matrix(s, c, q):
    xi, w = rule(c.prism, q)
    idx = s.cols(c)
    _, j, u, g = s.evaluate(c, xi)
    det = np.linalg.det(j)
    if not (det > 0).all():
        raise ValueError("inverted quadrature")
    err = max(
        abs(g.sum(axis=1)).max(),
        abs(u.sum(axis=1) - 1).max(),
        abs(s.xyz[idx].T @ g - np.eye(3)).max(),
    )
    return element(g, w * det), float(w @ det), float(det.min()), float(err)


def surface(s, c, p, q):
    uv, w = rule(len(p) == 3, q, 2)
    r, t = params(p, uv)
    x, j, u, g = s.evaluate(c, r)
    a = j @ t.T
    normal = np.cross(a[:, :, 0], a[:, :, 1])
    area = np.linalg.norm(normal, axis=1)
    return x, w * area, u, g, normal / area[:, None]


def assemble(s, q, cache):
    m = s.body.m
    ix = np.unique(np.concatenate([keys(s.cols(c), s.n) for c in m.cells]))
    data = np.zeros((len(ix), 3, 3))
    f = np.zeros((s.n, 3))
    vol = area = err = 0.0
    low = np.inf
    for c in m.cells:
        if c.index in cache:
            if c.affected:
                raise ValueError("stale extraction")
            record = cache[c.index]
        else:
            record = cell_matrix(s, c, q)
            if not c.affected:
                cache[c.index] = record
        block, v, d, e = record
        vol += v
        low = min(low, d)
        err = max(err, e)
        row = np.searchsorted(ix, keys(s.cols(c), s.n))
        data[row] += block
    for c, k, p in m.external:
        if c.tags[k] == "top":
            _, a, u, _, _ = surface(s, c, p, q)
            area += a.sum()
            f[s.cols(c), 2] -= a @ u
    row, col = np.divmod(ix, s.n)
    ptr = np.r_[0, np.bincount(row, minlength=s.n).cumsum()].astype(np.int32)
    k = sparse.bsr_matrix((data, col.astype(np.int32), ptr), shape=(3 * s.n,) * 2)
    if not np.array_equal(k.indices[ptr[:-1]], np.arange(s.n)):
        raise ValueError("missing diagonal")
    return (
        k,
        f,
        dict(volume=vol, area=area, affine_max=err, sample_det=low, blocks=len(ix)),
    )


def conditioning(a, solver):
    # Diagnostic Hager lower estimates of the 1-norm condition, not
    # certified spectral bounds. Reuse the same SPD factor for both scalings.
    diag = a.diagonal()
    res = {}
    for key, d in [("raw", np.ones_like(diag)), ("scaled", 1 / np.sqrt(diag))]:
        t = abs(a)
        norm = float((d * (t @ d + t.T @ d - diag * d)).max())
        del t
        x = np.full(len(d), 1 / len(d))
        seen = set()
        inv = 0.0
        for _ in range(5):
            y = solver.solve(x / d) / d
            inv = max(inv, float(np.sum(abs(y))))
            w = solver.solve(np.where(y >= 0, 1.0, -1.0) / d) / d
            j = int(abs(w).argmax())
            if j in seen or abs(w[j]) <= w @ x:
                break
            seen.add(j)
            x[:] = 0
            x[j] = 1
        res[key] = dict(condition1=norm * inv, steps=len(seen))
    return res


def equilibrium(s, k, rhs, load, diagnose):
    prescribed = np.zeros_like(rhs, bool)
    lift = np.zeros_like(rhs)
    if load == "U":
        prescribed[s.top, 2] = True
        lift[s.top, 2] = target()["d"]
        rhs = np.zeros_like(rhs)
    free = s.free[:, None] & ~prescribed
    a = components(k, s)
    keep = free[s.free].ravel()
    if not keep.all():
        a = a[keep, :][:, keep]
    f = (rhs - apply(k, lift))[free]
    u = lift.copy()
    solver = Cholesky()
    start = perf_counter()
    try:
        solver.factorize(a)
        u[free] = solver.solve(f)
        duration = perf_counter() - start
        cond = conditioning(a, solver) if diagnose else {}
    finally:
        solver.close()
    ku = apply(k, u)
    r = ku - rhs
    energy = float(np.vdot(u, ku) / 2)
    force = rhs.sum(0)
    base = r[~s.free].sum(0)
    reaction = np.where(prescribed, r, 0).sum(0)
    return u, dict(
        free=len(f),
        imposed=int(prescribed.sum()),
        energy=energy,
        force=force.tolist(),
        base=base.tolist(),
        reaction=reaction.tolist(),
        residual=float(np.linalg.norm(r[free]) / np.linalg.norm(f)),
        imbalance=float(np.linalg.norm(base + reaction + force) / np.linalg.norm(base)),
        work_error=float(abs((np.vdot(rhs, u) + np.vdot(lift, r)) / (2 * energy) - 1)),
        factor_s=duration,
        conditioning=cond,
    )


def trace(s, u, load):
    bottom = travel = tangent = 0.0
    total = area = 0.0
    for c, k, p in s.body.m.external:
        name = c.tags[k]
        if name not in ("base", "top"):
            continue
        _, w, b, _, _ = surface(s, c, p, 7)
        val = b @ u[s.cols(c)]
        if name == "base":
            bottom = max(bottom, float(abs(val).max()))
        else:
            total += w @ val[:, 2]
            area += sum(w)
            tangent = max(tangent, float(abs(val[:, :2]).max()))
            if load == "U":
                travel = max(travel, float(abs(val[:, 2] / target()["d"] - 1).max()))
    return dict(
        bottom=bottom, travel_error=travel, tangent=tangent, top_mean_mm=total / area
    )


def run(key, q, root, factory=Trial, kinds=("0", "b", "1")):
    start = perf_counter()
    body = Body(key)
    cache = {}
    print("mesh", key, body.lines, perf_counter() - start, flush=True)
    for kind in kinds:
        s = factory(body, kind)
        begin = perf_counter()
        k, f, geo = assemble(s, q, cache)
        elapsed = perf_counter() - begin
        print(s.key, q, geo, "assembly", elapsed, flush=True)
        for load in "PU":
            tag = f"{s.key}{load}{q}"
            u, answer = equilibrium(s, k, f, load, q == 6)
            report = dict(
                **geo,
                **answer,
                **trace(s, u, load),
                lines=body.lines,
                assembly_s=elapsed,
                peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            )
            if report["peak_KiB"] > 15 * 1024**2:
                raise MemoryError("budget")
            print(tag, report, flush=True)
            np.savez_compressed(root / (tag + ".npz"), u=u)
            (root / (tag + ".json")).write_text(
                json.dumps(report, indent=2, allow_nan=False) + "\n"
            )
        del k, f
        gc.collect()


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]), Path(sys.argv[3]))
