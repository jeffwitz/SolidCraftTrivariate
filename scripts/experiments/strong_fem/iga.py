"""Tensor rational Q2 or Q3 x Q3 x Q2 C0 elasticity on physical extrusions. Offline pilot."""

import json
import sys
import time
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from cvxopt import cholmod, spmatrix, matrix
from parts import part
from trace import Plane, lag, gradient


def quad(order, degree=2):
    t, w = np.polynomial.legendre.leggauss(order)
    t = (t + 1) / 2
    return w / 2, np.array(lag(t, degree)).T, gradient(t, degree).T


def assemble(ids, values, N):
    x, y = np.broadcast_arrays(ids[:, :, None], ids[:, None, :])
    return sp.coo_matrix((values.ravel(), (x.ravel(), y.ravel())), shape=(N, N)).tocsr()


def section(p, order):
    degree = p.degree
    w, b, d = quad(order, degree)
    kron = np.kron
    base = kron(b, b)
    du, dv = kron(d, b), kron(b, d)
    ids = np.array(
        [
            tile[i : i + degree + 1, j : j + degree + 1].ravel()
            for tile in p.ids
            for i in range(0, tile.shape[0] - 1, degree)
            for j in range(0, tile.shape[1] - 1, degree)
        ]
    )
    h = p.nodes[ids]
    geom = base @ h
    W = geom[:, :, 2:]
    xy = geom[:, :, :2] / W

    def derivative(D):
        g = D @ h
        return (g[:, :, :2] - xy * g[:, :, 2:]) / W

    u, v = derivative(du), derivative(dv)
    det = u[:, :, 0] * v[:, :, 1] - u[:, :, 1] * v[:, :, 0]
    assert det.min() > 0 and W.min() > 0
    wt = det * kron(w, w)
    weights = h[:, None, :, 2]
    R = base * weights / W
    ru = (du * weights - R * (du @ h)[:, :, 2:]) / W
    rv = (dv * weights - R * (dv @ h)[:, :, 2:]) / W
    dx = (v[:, :, 1:2] * ru - u[:, :, 1:2] * rv) / det[:, :, None]
    dy = (u[:, :, 0:1] * rv - v[:, :, 0:1] * ru) / det[:, :, None]
    fields = [dx, dy, R]
    K = {}
    for i in range(3):
        for j in range(i, 3):
            loc = fields[i].transpose(0, 2, 1) @ (wt[:, :, None] * fields[j])
            a = assemble(ids, loc, len(p.nodes))
            K[i, j] = (p.P.T @ a @ p.P).tocsr()
            K[j, i] = K[i, j].T.tocsr()
    return K, float(det.min()), float(wt.sum())


def axial(length, n, breaks=None):
    w, b, d = quad(4)
    dz = np.diff(breaks) if breaks is not None else np.full(n, length / n)
    ids = 2 * np.arange(n)[:, None] + np.arange(3)
    return {
        (i, j): assemble(
            ids,
            (a.T @ (w[:, None] * c))[None, :, :] * dz[:, None, None] ** (1 - i - j),
            2 * n + 1,
        )
        for i, a in enumerate((b, d))
        for j, c in enumerate((b, d))
    }


def slab(p, length, nz, order, breaks=None):
    P, det, area = section(p, order)
    A = axial(length, nz, breaks)
    W = {
        (i, j): sp.kron(A[i == 2, j == 2], P[i, j], format="csr")
        for i in range(3)
        for j in range(3)
    }
    mu = 210000 / 2.6
    lam = mu * 0.6 / 0.4
    diag = mu * (W[0, 0] + W[1, 1] + W[2, 2])
    K = sp.bmat(
        [
            [
                lam * W[i, j]
                + mu * W[j, i]
                + (diag if i == j else sp.csr_matrix(diag.shape))
                for j in range(3)
            ]
            for i in range(3)
        ],
        format="csr",
    )
    return K, area * length, det, P[2, 2] @ np.ones(len(p.free))


def traction_side(p, L, H, n):
    f = np.zeros(len(p.nodes))
    clamp = []
    for edge in p.boundary:
        if edge.p[0] == edge.q[0] == 0:
            clamp.extend(edge.ids)
        if edge.p[0] == edge.q[0] == L:
            assert edge.linear and len(set(edge.w)) == 1
            for i, (left, r) in enumerate(zip(edge.grid, edge.grid[1:])):
                f[edge.ids[2 * i : 2 * i + 3]] += (
                    float(abs(edge.p[1] - edge.q[1]) * (r - left))
                    * np.array([1, 4, 1])
                    / 6
                )
    fixed = np.flatnonzero(np.abs(p.xy[:, 0]) < 1e-10)
    assert set(p.P[clamp].indices) == set(fixed.tolist())
    az = axial(H, n)[0, 0] @ np.ones(2 * n + 1)
    return np.kron(az, p.P.T @ f), np.concatenate(
        [fixed + i * len(p.free) for i in range(2 * n + 1)]
    )


def z_nodes(breaks):
    return np.sort(np.r_[breaks, (breaks[:-1] + breaks[1:]) / 2])


def setup(k, n, order, study=None):
    level = study is not None and "level" in study
    d = study["level"] if level else part(k)
    H = d["H"]
    if study is None:
        groups = json.loads(Path(k + ".tiles.json").read_text())
        p = Plane(sum(groups, []), n)
        lower = np.linspace(0, H, n + 1)
    else:
        p, q, lower, upper = study["layers"]
    stats = [p.stats]
    nb = len(lower) - 1
    K, V, J, f = slab(p, H, nb, order, lower)
    xy = np.tile(p.xy, (2 * nb + 1, 1))
    z = np.repeat(z_nodes(lower), len(p.free))
    if k.startswith("M"):
        force, fixed = traction_side(p, d["L"], H, nb)
    else:
        if study is None:
            q = Plane(groups[1], n)
            upper = np.linspace(H, H + d["h"], n + 1)
        nt = len(upper) - 1
        stats.append(q.stats)
        U, vol, j, load = slab(q, d["h"], nt, order, upper)
        V += vol
        J = min(J, j)
        # Reuse the lower core displacement on the upper base without imposing
        # any constraint on the exposed horizontal shoulder or the upper layers.
        if level:
            T = study["T"]
        else:
            core = p.P[-len(q.nodes) :]
            T = core[q.free, :]
            assert abs(q.P @ T - core).max() < 1e-11
            if study is not None:
                study["T"] = T
        N = len(z)
        R = sp.hstack((sp.csr_matrix((T.shape[0], N - T.shape[1])), T))
        Q = sp.block_diag((R, sp.eye(len(q.free) * 2 * nt)), format="csr")
        Q3 = sp.block_diag([Q] * 3, format="csr")
        ids = (
            np.arange(3 * N).reshape(3, N)
            + (len(q.free) * 2 * nt) * np.arange(3)[:, None]
        )
        shape = Q3.shape[1]
        A = K.tocoo()
        ind = ids.ravel()
        K = (
            sp.coo_matrix(
                (A.data, (ind[A.row], ind[A.col])), shape=(shape, shape)
            ).tocsr()
            + Q3.T @ U @ Q3
        )
        xy = np.vstack((xy, np.tile(q.xy, (2 * nt, 1))))
        z = np.r_[z, np.repeat(z_nodes(upper)[1:], len(q.free))]
        fixed = np.arange(len(p.free))
        force = np.zeros(len(z))
        if level:
            fixed = np.flatnonzero(xy[:, 0] == 0)
        if level and study["floor"] is not None:
            force[N - len(p.free) : N] = study["floor"]
        else:
            force[-len(load) :] = load
    assert len(force) == len(z)
    return K, np.column_stack((xy, z)), force, fixed, stats, V, J


def bending_basis(study, fixed):
    """Odd in-plane and even transverse displacement for symmetric Z bending."""
    p, q, z, _ = study["layers"]
    assert q is None and np.allclose(z + z[::-1], z[-1], atol=1e-12, rtol=0)
    count = 2 * len(z) - 1
    half = count // 2
    eye = sp.eye(len(p.free), format="csr")
    keep = np.setdiff1d(np.arange(len(p.free)), fixed[: len(fixed) // count])
    assert np.array_equal(
        fixed,
        np.concatenate(
            [fixed[: len(fixed) // count] + i * len(p.free) for i in range(count)]
        ),
    )
    plan = eye[:, keep]
    a = np.eye(count)
    odd = sp.kron(a[:, :half] - a[:, ::-1][:, :half], plan, format="csr")
    even = sp.kron(
        np.column_stack((a[:, :half] + a[:, ::-1][:, :half], a[:, half])),
        plan,
        format="csr",
    )
    return sp.block_diag((odd, odd, even), format="csr")


def solve(k, n, order, study=None):
    start = time.time()
    K, xyz, f, fixed, stats, vol, det = setup(k, n, order, study)
    N = len(f)
    constrained = (fixed[None, :] + N * np.arange(3)[:, None]).ravel()
    free = np.setdiff1d(np.arange(N * 3), constrained)
    basis = None
    if study is not None and study.get("symmetry"):
        assert k.startswith("M")
        basis = bending_basis(study, fixed)
        A = sp.tril(basis.T @ (K @ basis), format="coo")
    else:
        A = sp.tril(K[free][:, free], format="coo")
    print(
        k,
        n,
        order,
        "free",
        len(free),
        "nnz",
        A.nnz,
        "volume",
        vol,
        "min det",
        det,
        flush=True,
    )
    Ac = spmatrix(A.data, A.row.astype(np.int64), A.col.astype(np.int64), size=A.shape)
    factor = cholmod.symbolic(Ac)
    cholmod.numeric(Ac, factor)
    level = study is not None and "level" in study
    for name in ["z"] if k.startswith("M") or level else ["x", "z"]:
        F = np.zeros((3, N))
        F[0 if name == "x" else 2] = f if name == "x" else -f
        rhs = matrix(F.ravel()[free] if basis is None else basis.T @ F.ravel())
        cholmod.solve(factor, rhs)
        u = np.zeros(N * 3)
        if basis is None:
            u[free] = np.asarray(rhs).ravel()
        else:
            u = basis @ np.asarray(rhs).ravel()
        r = K @ u - F.ravel()
        residual = np.linalg.norm(r[free]) / np.linalg.norm(F)
        r[free] = 0

        def wrench(t):
            t = t.reshape(3, N).T
            return np.r_[t.sum(0), np.cross(xyz, t).sum(0)].tolist()

        row = dict(
            case=k,
            n=n,
            gauss=order,
            load=name,
            work=float(F.ravel() @ u),
            ndof=len(free),
            volume=vol,
            area=float(f.sum()),
            external=wrench(F),
            reaction=wrench(r),
            residual=float(residual),
            stats=stats,
            min_planar_det=det,
        )
        if basis is not None:
            row["reduced"] = basis.shape[1]
            assert residual < 1e-6
        if study is not None:
            if study.get("audit"):
                row["patch_test"] = study["audit"](K, xyz)
                row["strain_work"] = float(u @ (K @ u))
            if study.get("spectrum"):
                row["spectrum"] = study["spectrum"](A, factor)
            return row, xyz, u.reshape(3, N)
        with open(k + ".iga.jsonl", "a") as out:
            print(json.dumps(row), file=out)
        print(
            name,
            row["work"],
            row["external"],
            residual,
            "seconds",
            round(time.time() - start, 2),
            flush=True,
        )


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        k, *sizes = arg.split(":")
        if not sizes:
            Path(k + ".iga.jsonl").write_text("")
        for n, order in (
            [tuple(map(int, sizes))] if sizes else [(1, 8), (2, 8), (2, 12), (4, 8)]
        ):
            solve(k, n, order)
