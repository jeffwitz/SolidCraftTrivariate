"""Eliminate three elastic interior unknowns independently on each regular box."""

import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from atlas import load
from bubbles import sites
from scipy.sparse.linalg import LinearOperator, cg
from sparse_spd import Cholesky


def coupling(i, j, ms, diag, n, mat):
    nu = mat["poisson"]
    mu = mat["young_mpa"] / (2 * (1 + nu))

    def blocks(g):
        return mu * (
            2 * nu / (1 - 2 * nu) * g
            + g.transpose(0, 2, 1)
            + np.trace(g, axis1=1, axis2=2)[:, None, None] * np.eye(3)
        )

    order = np.lexsort((j, i))
    ind = np.r_[0, np.cumsum(np.bincount(i, minlength=n))]
    cross = sp.bsr_matrix(
        (blocks(ms[order]), j[order], ind), shape=(3 * n, 3 * len(diag))
    )
    d = blocks(diag)
    np.linalg.cholesky(d)
    return cross, d


def recover(cross, d, u):
    forces = (cross.T @ u).reshape(-1, 3, 1)
    return -np.linalg.solve(d, forces).ravel()


def condensed(k, b, c, d, global_inverse, initial):
    def act(v):
        return k @ v + c @ recover(c, d, v)

    pre = LinearOperator(
        k.shape, matvec=lambda x: global_inverse(np.ascontiguousarray(x)), dtype=float
    )
    lhs = LinearOperator(k.shape, matvec=act, dtype=float)
    x, err = cg(lhs, b, x0=initial, M=pre, rtol=1e-11, atol=0, maxiter=100)
    if err:
        raise ValueError(f"condensed PCG failure {err}")
    return x, recover(c, d, x)


def resultant(f, b, load, traction):
    # The free basis sums to the signed height, not one. Check its
    # integrated force moment separately from the physical resultant.
    v = np.asarray(traction) @ f["rot"]
    np.testing.assert_allclose(
        b.reshape(-1, 3).sum(0), v * (load[:, 2] @ load[:, 3]), rtol=1e-10, atol=1e-9
    )
    return v * load[:, 3].sum()


def direct(k, b, c, d):
    # Full-system solve; local equilibrium also checks the condensed signs.
    diag = sp.block_diag([sp.csr_matrix(block) for block in d], format="csr")
    upper = sp.bmat(
        [[sp.triu(k, format="csr"), c], [None, sp.triu(diag, format="csr")]],
        format="csr",
    )
    upper.sort_indices()
    solver = Cholesky()
    try:
        solver.factorize(upper)
        z = solver.solve(np.r_[b, np.zeros(c.shape[1])])
    finally:
        solver.close()
    x, beta = z[: len(b)], z[len(b) :]
    np.testing.assert_allclose(beta, recover(c, d, x), atol=1.0e-10, rtol=1.0e-7)
    return x, beta


def solve(q, replay=False, iterative=False):
    mat = load("job.json")["material"]
    f = sites()
    k = sp.load_npz(f"global{q}.npz")
    b = np.load(f"b{q}.npy")
    a = np.load(f"local{q}.npz")
    i, j = a["ij"].T
    cross, d = coupling(i, j, a["ms"], a["diag"], len(b) // 3, mat)
    points = np.load(f"panels{q}.npy", mmap_mode="r")
    volume = points[:, 3].sum()
    area = np.load("load.npy")[:, 3].sum()

    def save(name, u, beta):
        r = k @ u - b
        local = np.zeros(0)
        if len(beta):
            r += cross @ beta
            local = cross.T @ u + (d @ beta.reshape(-1, 3, 1)).ravel()
        force = resultant(
            f, b, np.load("load.npy"), load("job.json")["loads"][0]["vector_mpa"]
        )
        # Same prescribed-translation lift as the MLS control. Bubble lift is zero.
        reaction = -force - r.reshape(-1, 3).sum(0) / f["x"][:, 2].max()
        rec = dict(
            strain_energy_n_mm=b @ u / 2,
            free_dofs=len(u) + len(beta),
            relative_residual=np.linalg.norm(np.r_[r, local]) / np.linalg.norm(b),
            applied_force_n=force.tolist(),
            reaction_force_n=reaction.tolist(),
            volume_mm3=volume,
            area_mm2=area,
            samples=len(points),
        )
        print(name, q, rec, flush=True)
        if not replay:
            np.savez(f"{name}{q}", u=u.reshape(-1, 3), beta=beta.reshape(-1, 3))
        Path(f"{name}{q}.json").write_text(json.dumps(rec, allow_nan=False))

    if replay:
        for name in ("control", "hybrid"):
            with np.load(f"{name}{q}.npz") as a:
                save(name, a["u"].ravel(), a["beta"].ravel())
        return
    solver = Cholesky()
    try:
        solver.factorize(sp.triu(k, format="csr"))
        u = solver.solve(b)
        save("control", u, np.empty(0))
        if iterative:
            x, beta = condensed(k, b, cross, d, solver.solve, u)
        else:
            solver.close()
            x, beta = direct(k, b, cross, d)
        save("hybrid", x, beta)
        gain = (
            (x - u) @ (k @ (x - u))
            + 2 * beta @ (cross.T @ (x - u))
            + (beta.reshape(-1, 1, 3) @ d @ beta.reshape(-1, 3, 1)).sum()
        )
        np.testing.assert_allclose(gain, b @ (x - u), atol=1e-10)
    finally:
        solver.close()


if __name__ == "__main__":
    solve(int(sys.argv[1]), "--replay" in sys.argv, "--iterative" in sys.argv)
