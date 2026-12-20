"""Linear elasticity on certified product or local volume charts, without stress fitting."""

import os
import numpy as np
from scipy import sparse
from .recipe_space import basis, section, lame
from .rim_space import Volume, integrate


def rule(q):
    x, w = np.polynomial.legendre.leggauss(q)
    return (x + 1) / 2, w / 2


def plane(chart, x, w):
    uv = np.stack(np.meshgrid(x, x, indexing="ij"), axis=-1).reshape(-1, 2)
    xy, v, g, j = section(chart, uv)
    da = np.outer(w, w).ravel() * np.linalg.det(j)
    return xy, v, [g[:, :, 0], g[:, :, 1], v], da


def stiffness(f, da, b, t, w, h, lam, mu):
    # ∫ ∂i Na ∂j Nb factors into a section and an axial integral. Block
    # indices (section,z) on both sides; no 3D quadrature array is stored.
    v, d = b
    g = [v @ t, v @ t, (d @ t) / h]
    m = 4 * f[0].shape[1]
    a = np.empty((m, m, 3, 3))
    for i, j in np.ndindex(3, 3):
        xy = f[i].T @ (da[:, None] * f[j])
        z = g[i].T @ ((h * w)[:, None] * g[j])
        a[:, :, i, j] = np.kron(xy, z)
    return lam * a + mu * (
        a.swapaxes(-1, -2)
        + np.trace(a, axis1=-2, axis2=-1)[:, :, None, None] * np.eye(3)
    )


def assemble(space, mat, q, traction, side=None):
    if not space.p < q <= 32:
        raise ValueError("insufficient or unsupported integration order")
    x, w = rule(q)
    n = space.size
    b = basis(3, x)
    rhs = np.zeros((n, 3))
    volume = area = 0.0
    ids = space.ids.reshape(len(space.rows), -1)

    def keys(row):
        return (row[:, None] * n + row[None, :]).ravel()

    pattern = np.unique(np.concatenate([keys(row) for row in ids]))
    blocks = np.zeros((len(pattern), 3, 3))
    if isinstance(space, Volume):
        if side or traction is None:
            raise ValueError("volumetric solver requires cap traction")
        for row, (ke, vol, da, tload) in zip(
            ids, integrate(space, mat, x, w, traction), strict=True
        ):
            blocks[np.searchsorted(pattern, keys(row))] += ke.reshape(-1, 3, 3)
            volume += vol
            area += da
            rhs[row] += tload
    else:
        for r, row, t, (_, h) in zip(
            space.rows, ids, space.transforms, space.spans, strict=True
        ):
            if not r["layer"]:
                chart = space.charts[r["column"]]
                xy, v, f, da = plane(chart, x, w)
            ke = stiffness(f, da, b, t, w, h, *lame(mat))
            blocks[np.searchsorted(pattern, keys(row))] += ke.reshape(-1, 3, 3)
            volume += h * da.sum()
            if r["layer"] == r["layers"] - 1:
                area += da.sum()
                if traction is not None:
                    rhs[row[3::4]] += v.T @ (da[:, None] * traction(xy))
            if side and r["wall"] and r["wall"]["side"] == 1:
                a, u, _, j = section(chart, np.column_stack([np.ones_like(x), x]))
                normal = j[:, [1, 0], 1] * [1, -1]
                line = u.T @ (w[:, None] * side(a, normal))
                rhs[row] += np.einsum("ic,k->ikc", line, h * w @ b[0] @ t).reshape(
                    -1, 3
                )
    i, j = np.divmod(pattern, n)
    starts = np.r_[0, np.bincount(i, minlength=n).cumsum()]
    k = sparse.bsr_matrix((blocks, j, starts), shape=(3 * n, 3 * n)).tocsr()
    return k, rhs, float(volume), float(area)


def clamp(space):
    fixed = np.zeros((space.size, 3), bool)
    for r, grid in zip(space.rows, space.ids, strict=True):
        if not r["layer"]:
            fixed[grid[:, :, 0]] = True
    return fixed


def solve(space, mat, q, traction, *, side=None, fixed=None):
    k, rhs, volume, area = assemble(space, mat, q, traction, side)
    if fixed is None:
        fixed = space.fixed if isinstance(space, Volume) else clamp(space)
    free = ~fixed.ravel()
    a = k[free, :][:, free].tocsr()
    b = rhs.ravel()[free]
    u = np.zeros(k.shape[0])
    mode = os.getenv("SCT_THB_DIRECT", "scipy")
    if mode == "mkl":
        from experiments.sparse_spd import Cholesky

        direct = Cholesky()
        try:
            direct.factorize(sparse.triu(a, format="csr"))
            u[free] = direct.solve(b)
        finally:
            direct.close()
    else:
        u[free] = sparse.linalg.spsolve(a, b, permc_spec="MMD_AT_PLUS_A")
    internal = k @ u
    residual = internal - rhs.ravel()
    rel = float(np.linalg.norm(residual[free]) / (np.linalg.norm(b) or 1.0))
    if not rel <= 1.0e-8:
        raise ArithmeticError(f"recipe relative residual {rel}")
    reaction = np.where(fixed, residual.reshape(-1, 3), 0.0)
    metrics = dict(
        engine="Rust certification + SciPy",
        linear_solver=mode,
        analysis_cells=len(space.rows),
        free_dofs=len(b),
        relative_residual=rel,
        volume_mm3=volume,
        loaded_area_mm2=area if traction is not None else None,
        reaction_force_n=reaction.sum(0).tolist(),
        applied_force_n=rhs.sum(0).tolist(),
        strain_energy_n_mm=float(u @ internal / 2),
        external_work_n_mm=float(u @ rhs.ravel()),
        c1_faces=space.smooth,
        c0_only_faces=space.rough,
        degree=space.degree,
        quadrature_order=q,
    )
    return u.reshape(-1, 3), metrics
