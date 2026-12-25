"""Offline linear elasticity on extruded C0 elements with strong interface traces."""

from itertools import product
import numpy as np
from scipy import sparse as sp
from cvxopt import cholmod, spmatrix, matrix
from native import require
from field import Element, shape, gauss
from ties import setup

MU = 210000 / 2.6
LAM = 1.5 * MU


def planar(elements, order, xy):
    ids = np.unique(np.concatenate([e.gids for e in elements]))
    locs = [np.searchsorted(ids, e.gids) for e in elements]
    blocks = [e.blocks(order, xy) for e in elements]
    rows = np.concatenate([np.repeat(i, len(i)) for i in locs])
    cols = np.concatenate([np.tile(i, len(i)) for i in locs])
    fields = {}
    for i, j in blocks[0]:
        mat = sp.coo_matrix(
            (np.concatenate([b[i, j].ravel() for b in blocks]), (rows, cols)),
            shape=(len(ids),) * 2,
        ).tocsr()
        fields[i, j] = mat
        fields[j, i] = mat.T.tocsr()
    return ids, fields


def axial(breaks):
    q, w = gauss(4)
    b, d = shape(q)
    result = {}
    for diff1, diff2 in product([False, True], repeat=2):
        a, b2 = (d if diff1 else b), (d if diff2 else b)
        base = a.T @ (w[:, None] * b2)
        mat = np.zeros((len(breaks) * 2 - 1,) * 2)
        for k, length in enumerate(np.diff(breaks)):
            region = slice(2 * k, 2 * k + 3)
            mat[region, region] += base * length ** (1 - int(diff1) - int(diff2))
        result[diff1, diff2] = sp.csr_matrix(mat)
    return result


def stiffness(planar, breaks):
    a = axial(breaks)
    m = {
        (i, j): sp.kron(a[i == 2, j == 2], p, format="csr")
        for (i, j), p in planar.items()
    }
    laplace = MU * sum(m[i, i] for i in range(3))
    return sp.bmat(
        [
            [
                LAM * m[i, j] + MU * m[j, i] + (laplace if i == j else 0)
                for j in range(3)
            ]
            for i in range(3)
        ],
        format="csr",
    )


def assemble(body, n, order, local=False):
    cells, ids, xy, checks, _ = setup(body, n, local=local)
    lo, hi = sorted(set(c.height for c in cells))
    high_ids = {
        p["id"]
        for p in body["parents"]
        if any(c.pid == p["id"] and c.height == hi for c in cells)
    }
    top = [
        r
        for r in body["boundary_regions"]
        if r["region"]["axis"] == 2
        and r["region"]["upper"]
        and r["region"]["parent"] in high_ids
    ]
    require(
        {r["region"]["parent"] for r in top} == high_ids
        and all(
            r["lineage"]["role"] == "cap_end"
            and r["region"]["domain"] == [[[0, 1], [1, 1]]] * 2
            for r in top
        ),
        "top coverage",
    )
    elems = [Element(c, ids) for c in cells]
    allids, base = planar(elems, order, xy)
    require(np.array_equal(allids, np.arange(len(xy))), "unused DOF")
    upper, pad = planar([e for e in elems if e.cell.height == hi], order, xy)
    t = np.linspace(0, 1, n + 1)
    z = [float(lo) * (1 - (1 - t) ** 2), float(lo) + float(hi - lo) * t * t]

    def xyz(indices, breaks):
        levels = np.sort(np.r_[breaks, (breaks[:-1] + breaks[1:]) / 2])
        return np.column_stack(
            (np.tile(xy[indices], (len(levels), 1)), np.repeat(levels, len(indices)))
        )

    lower = xyz(allids, z[0])
    points = np.vstack([lower, xyz(upper, z[1])[len(upper) :]])
    N = len(points)
    base_indices = np.arange(len(lower))
    # Reuse the actual top nodes of the lower band on the taller columns.
    upper_indices = np.r_[len(lower) - len(xy) + upper, np.arange(len(lower), N)]
    K = sp.csr_matrix((3 * N, 3 * N))
    for indices, blocks, grid in zip([base_indices, upper_indices], [base, pad], z):
        local = stiffness(blocks, grid).tocoo()
        ix = (indices[None, :] + N * np.arange(3)[:, None]).ravel()
        K = (
            K
            + sp.coo_matrix(
                (local.data, (ix[local.row], ix[local.col])), shape=K.shape
            ).tocsr()
        )
    force = np.zeros((N, 3))
    force[-len(upper) :, 2] = -np.asarray(pad[2, 2].sum(axis=1)).ravel()
    volume = float(base[2, 2].sum() * float(lo) + pad[2, 2].sum() * float(hi - lo))
    return (
        K,
        points,
        force,
        volume,
        checks,
        (
            elems,
            z,
            base_indices.reshape(2 * n + 1, -1),
            upper_indices.reshape(2 * n + 1, -1),
            upper,
        ),
    )


def audit(K, x, v):
    scale = np.max(np.abs(K).sum(axis=1))
    rigid = energy = 0.0
    for e in np.eye(3):
        for r in (np.cross(x, e), np.broadcast_to(e, x.shape)):
            u = r.T.ravel()
            rigid = max(rigid, np.linalg.norm(K @ u) / (scale * np.linalg.norm(u)))
    for i, j in product(range(3), repeat=2):
        r = np.zeros_like(x)
        r[:, i] = x[:, j]
        u = r.T.ravel()
        energy = max(
            energy, abs(u @ (K @ u) / (v * (LAM + 2 * MU if i == j else MU)) - 1)
        )
    return float(rigid), float(energy)


def wrench(x, f):
    return np.r_[f.sum(axis=0), np.cross(x, f).sum(axis=0)]


def solve(body, n, order, theory, local=False):
    K, x, force, volume, stats, context = assemble(body, n, order, local)
    v, expected = theory
    rigid, energy = audit(K, x, v)
    fixed = np.flatnonzero(x[:, 0] == 0)
    require(len(fixed) > 0 and not force[fixed].any(), "support")
    ix = (fixed[None, :] + len(x) * np.arange(3)[:, None]).ravel()
    free = np.setdiff1d(np.arange(len(x) * 3), ix)
    A = sp.tril(K[free][:, free], format="coo")
    rhs = force.T.ravel()
    sol = matrix(rhs[free])
    cholmod.linsolve(spmatrix(A.data, A.row, A.col, size=A.shape), sol)
    u = np.zeros_like(rhs)
    u[free] = np.asarray(sol).ravel()
    r = K @ u - rhs
    load = wrench(x, force)
    reaction = wrench(x[fixed], r.reshape(3, -1).T[fixed])

    def relative(a, b):
        return float(np.linalg.norm(a - b) / np.linalg.norm(b))

    checks = dict(
        volume_error=abs(volume / v - 1),
        area_error=abs(load[2] / expected[2] - 1),
        force=relative(load[:3], expected[:3]),
        moment=relative(load[3:], expected[3:]),
        balance=relative(-reaction[:3], expected[:3]),
        torque=relative(-reaction[3:], expected[3:]),
        residual=float(np.linalg.norm(r[free]) / np.linalg.norm(rhs)),
        rigid=rigid,
        energy=energy,
    )
    return (
        dict(
            n=n,
            order=order,
            work=float(rhs @ u),
            dofs=len(free),
            checks=checks,
            stats=stats,
        ),
        context,
        u.reshape(3, -1).T,
    )
