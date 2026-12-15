"""Physical products of globally coupled scalar functions, offline trial."""

import numpy as np
from scipy.linalg import qr


def products(v, g, x):
    """Columns grouped as N, xN, yN, zN. Use one frame across shared supports."""
    a = np.column_stack([np.ones(len(x)), x])
    val = a[:, :, None] * v[:, None, :]
    if g is None:
        return val.reshape(len(v), -1), None
    grad = a[:, :, None, None] * g[:, None, :, :]
    grad[:, 1:] += np.eye(3)[None, :, None, :] * v[:, None, :, None]
    return val.reshape(len(v), -1), grad.reshape(len(v), -1, 3)


def independent(samples):
    """Equilibrate, rank-reveal and whiten in the sampled H1 metric."""
    n = np.linalg.norm(samples, axis=0)
    if np.any(n <= 0) or not np.isfinite(n).all():
        raise ValueError("invalid mode")
    _, r, idx = qr(samples / n, pivoting=True, mode="economic")
    rank = np.count_nonzero(abs(r.diagonal()) > 1e-10)
    if rank >= len(samples):
        raise ValueError("undersampled")
    return np.eye(len(n))[:, idx[:rank]] @ np.linalg.inv(r[:rank, :rank]) / n[:, None]


def deficits(c, points):
    """Quotient out local scalar gradients before measuring physical quadratics."""
    from affine_space import basis

    v, d, j = basis(c, points)
    g = d @ np.linalg.inv(j)
    xyz = np.array(c["field_xyz"])
    x = xyz - xyz.mean(0)
    h = np.linalg.norm(x, axis=1).max()
    x /= h
    pos = v @ x
    det = np.linalg.det(j)
    if not np.all(det > 0):
        raise ValueError("invalid metric")
    w = np.sqrt(det)
    z = (g * w[:, None, None]).transpose(0, 2, 1).reshape(-1, len(x))
    q, r, _ = qr(z, mode="economic", pivoting=True)
    q = q[:, : len(x) - 1]
    if abs(r[len(x) - 2, len(x) - 2]) < 1e-11 * abs(r[0, 0]):
        raise ValueError("unresolved gradient rank")

    def residual(a):
        y = (a * w[:, None, None]).transpose(0, 2, 1).reshape(-1, a.shape[1])
        return y - q @ (q.T @ y)

    i, k = np.triu_indices(3)
    eye = np.eye(3)
    quad = (pos[:, i, None] * eye[k] + pos[:, k, None] * eye[i]) / h
    quad[:, i != k] *= np.sqrt(2)
    target = residual(quad)
    return v, g, pos, h, residual, target


def choose(cells, p, protected=False):
    """Select whole coupled columns from local gradient defects, then audit global rank."""
    from affine_space import basis, rule
    from affine_mixed import collapsed

    uv, _ = rule(5, 2)
    points = rule(5, 3)[0]
    blocks = []
    marked = set()
    for c in cells:
        mid = np.linalg.inv(basis(c, np.full((1, 3), 0.5))[2])[0]
        if not any(
            collapsed(
                np.linalg.norm(
                    np.linalg.inv(basis(c, np.insert(uv, k, s, axis=1))[2])[:, k],
                    axis=1,
                ),
                np.linalg.norm(mid[k]),
            )
            for k in range(3)
            for s in (0, 1)
        ):
            continue
        v, g, pos, h, residual, target = deficits(c, points)
        if np.linalg.norm(target) < 1e-9 * np.sqrt(h):
            continue
        a = p[c["scalar_dofs"]]
        ids = np.unique(a.indices)
        a = a[:, ids].toarray()
        _, grad = products(v @ a, np.einsum("ni,qnj->qij", a, g), pos * h)
        m = residual(grad[:, len(ids) :])
        # Include all three coordinate directions for every overlapping support.
        names = (3 * ids[None, :] + np.arange(3)[:, None]).ravel()
        marked.update(names)
        _, r = qr(m, mode="economic")
        blocks.append((names, r))
    if not blocks:
        raise ValueError("no compressed cell with unresolved quadratic gradients")
    keys = np.array(sorted(marked))
    print("product candidates", len(blocks), len(keys), flush=True)
    # Bound a single in-place Gram factor by bytes. No change to rank tolerance.
    if len(keys) ** 2 * np.dtype(float).itemsize > 512 * 1024**2:
        raise ValueError("dense product rank budget")
    gram = np.zeros((len(keys), len(keys)), order="F")
    for names, r in blocks:
        idx = np.searchsorted(keys, names)
        gram[np.ix_(idx, idx)] += r.T @ r
    from scipy.linalg.lapack import dpstrf

    _, perm, rank, _ = dpstrf(gram, tol=1e-12 * gram.diagonal().max(), overwrite_a=True)
    if not rank:
        raise ValueError("empty product rank")
    chosen = keys[perm[:rank] - 1]
    if protected:
        return chosen, np.setdiff1d(keys, chosen)
    return chosen


def attach(cells, p, keys, omitted=None):
    """Center at a global pivot so the same function is used on every adjacent cell."""
    from affine_space import affine_pivots
    from scipy import sparse

    xyz = np.empty((p.shape[0], 3))
    for c in cells:
        xyz[c["scalar_dofs"]] = c["field_xyz"]
    _, piv = affine_pivots(p, xyz)
    if omitted is not None:
        # Keep the six symmetric combinations of discarded products, modulo
        # the already represented scalar space. A common origin is essential.
        center = xyz.mean(0)
        coords = xyz[piv] - center
        i, j = np.triu_indices(3)
        w = np.zeros((p.shape[1], 3, 6))
        for mode, (a, b) in enumerate(zip(i, j)):
            w[:, a, mode] += coords[:, b] * 0.5
            w[:, b, mode] += coords[:, a] * 0.5
        w = w.reshape(-1, 6)
        w[np.setdiff1d(np.arange(len(w)), omitted)] = 0
        if np.linalg.matrix_rank(w) != 6:
            raise ValueError("dependent protected coefficients")
        combo = p @ w.reshape(p.shape[1], 18)
    for c in cells:
        mat = p[c["scalar_dofs"]][:, keys // 3]
        active = np.flatnonzero(mat.getnnz(axis=0))
        extra = omitted is not None and np.any(combo[c["scalar_dofs"]])
        if not len(active) and not extra:
            continue
        idx = keys[active]
        c["products"] = dict(
            matrix=mat[:, active].toarray().tolist(),
            axes=(idx % 3).tolist(),
            origin=xyz[piv[idx // 3], idx % 3].tolist(),
        )
        if extra:
            c["products"]["combo"] = combo[c["scalar_dofs"]].tolist()
            c["products"]["center"] = center.tolist()
        c["scalar_dofs"] += list(map(int, p.shape[0] + active))
        if extra:
            c["scalar_dofs"] += list(
                range(p.shape[0] + len(keys), p.shape[0] + len(keys) + 6)
            )
    return sparse.block_diag(
        (p, sparse.eye(len(keys) + (6 if omitted is not None else 0))), format="csr"
    )


def extend(c, v, d, j, net):
    data = c["products"]
    a = np.asarray(data["matrix"])
    axes = data["axes"]
    pos = (v @ net)[:, axes] - data["origin"]
    w = v @ a
    dv = (
        np.einsum("ni,qnj->qij", a, d) * pos[:, :, None] + w[:, :, None] * j[:, axes, :]
    )
    val = np.column_stack((v, w * pos))
    deriv = np.concatenate((d, dv), axis=1)
    if "combo" in data:
        combo = np.array(data["combo"]).reshape(len(net), 3, 6)
        pos = v @ (net - data["center"])
        coef = np.einsum("ni,iak->nak", v, combo)
        extra = np.einsum("na,nak->nk", pos, coef)
        de = np.einsum("nak,naj->nkj", coef, j) + np.einsum(
            "na,iak,nij->nkj", pos, combo, d, optimize=True
        )
        val = np.column_stack((val, extra))
        deriv = np.concatenate((deriv, de), axis=1)
    return val, deriv
