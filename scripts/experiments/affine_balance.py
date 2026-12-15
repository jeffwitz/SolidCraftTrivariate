"""Consistent interface and prescribed-traction least squares trial."""

import numpy as np
from scipy import sparse
from affine_space import basis, face_pairs, orient, rule, boundary


def jump(body, cells, n, q, screen=False, center=False, factors=None):
    uv, w = rule(q, 2)
    rows = []
    cols = []
    vals = []
    count = 0
    for a, b, o, _ in face_pairs(body, cells):
        blocks = []
        ids = []
        den = 0
        mid = 0
        for (i, k, s), pts in [(a, uv), (b, orient(uv, o))]:
            c = cells[i]
            _, d, j = basis(c, np.insert(pts, k, s, axis=1))
            inv = np.linalg.inv(j)
            norm = np.linalg.norm(inv[:, k], axis=1)
            den += norm
            if screen or center or factors is not None:
                mid += np.linalg.norm(
                    np.linalg.inv(basis(c, np.full((1, 3), 0.5))[2])[0, k]
                )
            if not blocks:
                area = np.linalg.det(j) * norm
                normal = inv[:, k] / norm[:, None]
            blocks.append((d @ (inv @ normal[:, :, None]))[:, :, 0])
            ids.extend(c["scalar_dofs"])
        idx, inv = np.unique(ids, return_inverse=True)
        m = np.zeros((len(w), len(idx)))
        np.add.at(m.T, inv, np.column_stack([blocks[0], -blocks[1]]).T)
        if factors is not None:
            from affine_mixed import factor

            block = factor(m, w * area, den, mid)
            if len(block):
                factors.append((idx, block))
        if screen:
            if np.median(den) < 100 * mid:
                continue
            from scipy.linalg import qr

            _, sv, v = np.linalg.svd(m / mid, full_matrices=False)
            rank = int((sv > 100).sum())
            t = v[:rank]
            _, _, perm = qr(t, pivoting=True, mode="economic")
            t = np.linalg.solve(t[:, perm[:rank]], t)
            ii, jj = np.where(abs(t) > 1e-12)
            rows.append(ii + count)
            cols.append(idx[jj])
            vals.append(t[ii, jj])
            count += rank
            continue
        rows.append(np.repeat(idx, len(idx)))
        cols.append(np.tile(idx, len(idx)))
        vals.append(
            (m.T @ ((w * area * 2 / (mid if center else den))[:, None] * m)).ravel()
        )
    if not vals:
        return sparse.csr_matrix((0 if screen else n, n))
    return sparse.coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(count if screen else n, n),
    ).tocsr()


def traction(body, cells, n, job, q):
    mat = job["material"]
    nu = mat["poisson"]
    mu = 1 / (2 * (1 + nu))
    lam = 2 * mu * nu / (1 - 2 * nu)
    (load,) = job["loads"]
    uv, w = rule(q, 2)
    rows = []
    cols = []
    vals = []
    rhs = np.zeros(n * 3)
    for c, k, t in boundary(body, cells, load["select"]["feature"]):
        _, d, j = basis(c, np.insert(uv, k, t, axis=1))
        inv = np.linalg.inv(j)
        norm = np.linalg.norm(inv[:, k], axis=1)
        normal = (2 * t - 1) * inv[:, k] / norm[:, None]
        g = d @ inv
        m = lam * np.einsum("ni,nka->nika", normal, g)
        m += mu * np.einsum("na,nki->nika", normal, g)
        m += mu * np.einsum("nj,nkj,ia->nika", normal, g, np.eye(3))
        m = m.reshape(len(w), 3, -1)
        wt = w * np.linalg.det(j)
        idx = (np.array(c["scalar_dofs"])[:, None] * 3 + np.arange(3)).ravel()
        rhs[idx] += np.einsum("nik,n,i->k", m, wt, load["vector_mpa"])
        rows.append(np.repeat(idx, len(idx)))
        cols.append(np.tile(idx, len(idx)))
        vals.append(
            (
                m.reshape(len(w) * 3, -1).T
                @ (wt[:, None, None] * m).reshape(len(w) * 3, -1)
            ).ravel()
        )
    return sparse.coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(3 * n, 3 * n),
    ).tocsr(), rhs


def balance(body, cells, job, k, f, gamma, q, center=False, factors=None):
    n = len(f) // 3
    a = jump(body, cells, n, q, center=center, factors=factors)
    b, rhs = traction(body, cells, n, job, q)
    penalty = (
        gamma
        * job["material"]["young_mpa"]
        * (sparse.kron(a, sparse.eye(3), format="csr") + b)
    )
    return k + penalty, f + gamma * rhs


def filtered(b, modes):
    from scipy.linalg import qr

    ids = np.unique(b.indices)
    if max(b.shape[0], len(ids)) > 3000:
        raise ValueError("screen size")
    _, s, v = np.linalg.svd(b[:, ids].toarray(), full_matrices=False)
    rank = int((s > 1e-8).sum())
    print("screen rank", rank, len(ids), s[rank - 3 : rank + 3], flush=True)
    t = v[:rank]
    # Remove amplified roundoff along modes that every jump must annihilate.
    if abs(b @ modes).max() > 1e-8:
        raise ValueError("screen affine incompatibility")
    t = t - (t @ modes[ids]) @ np.linalg.pinv(modes[ids])
    _, _, perm = qr(t, pivoting=True, mode="economic")
    piv = ids[perm[:rank]]
    free = np.setdiff1d(np.arange(b.shape[1]), piv)
    values = np.linalg.solve(t[:, perm[:rank]], -t[:, perm[rank:]])
    rows, cols = np.where(abs(values) > 1e-11)
    r = sparse.eye(b.shape[1], format="csr")[:, free]
    return r + sparse.csr_matrix(
        (
            values[rows, cols],
            (piv[rows], np.searchsorted(free, ids[perm[rank:][cols]])),
        ),
        shape=r.shape,
    )
