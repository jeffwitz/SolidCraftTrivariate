"""Local normal derivative modes as auxiliary unknowns, no displacement deletion."""

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu


def collapsed(den, mid):
    """Reuse the two-order amplification trigger from the screening trial."""
    if not (
        np.isfinite(mid) and mid > 0 and np.all(np.isfinite(den)) and np.all(den > 0)
    ):
        raise ValueError("invalid inverse thickness")
    return np.median(den) >= 100 * mid


def factor(m, area, den, mid):
    # A two-order collapse is the existing screen trigger. Add only the
    # positive difference between center and face thickness weights.
    if not (mid > 0 and np.all(area > 0) and np.all(den > 0)):
        raise ValueError("invalid face metric")
    if not collapsed(den, mid):
        return np.empty((0, m.shape[1]))
    scale = np.sqrt(area * 2 * np.maximum(0, 1 / mid - 1 / den))
    a = scale[:, None] * m
    _, s, v = np.linalg.svd(a, full_matrices=False)
    rank = np.count_nonzero(s > s[0] * max(a.shape) * np.finfo(float).eps)
    return s[:rank, None] * v[:rank]


def operator(factors, n, modulus):
    blocks = []
    for ids, b in factors:
        i, j = np.nonzero(b)
        blocks.append(sparse.csr_matrix((b[i, j], (i, ids[j])), shape=(len(b), n)))
    return sparse.kron(
        sparse.vstack(blocks) * np.sqrt(modulus), sparse.eye(3), format="csr"
    )


def project_mixed(k, force, p, factors, modulus, base=None, border=0):
    t = sparse.kron(p, sparse.eye(3), format="csr")
    f = t.T @ force
    b = operator(factors, p.shape[0], modulus)
    a = b @ t
    system = sparse.bmat(
        [[t.T @ (k @ t), a.T], [a, -sparse.eye(a.shape[0])]], format="csc"
    )
    print("mixed", len(factors), system.shape, system.nnz, flush=True)
    if border:
        from product_schur import Schur

        lu = Schur(system, len(f), border)
    else:
        lu = splu(system)
    del system, a
    t, k, b = [v.astype(np.longdouble) for v in (t, k, b)]
    y = lu.solve(np.r_[f, np.zeros(b.shape[0])]).astype(np.longdouble)
    for it in range(12 if border else 6):
        u = t @ y[: len(f)]
        aux = y[len(f) :]
        ku = k @ u
        if border:
            for i in range(k.shape[0] - border, k.shape[0]):
                section = slice(k.indptr[i], k.indptr[i + 1])
                ku[i] = np.sum(k.data[section] * u[k.indices[section]])
        r = ku - force + b.T @ aux
        primal = t.T @ r
        dual = b @ u - aux
        err = float(np.linalg.norm(primal) / np.linalg.norm(f))
        defect = float(
            np.linalg.norm(dual)
            / max(np.linalg.norm(aux), np.sqrt(abs(u @ force)), np.finfo(float).tiny)
        )
        print("mixed residual", it, err, defect, flush=True)
        if (
            (border and max(err, defect) < 1e-8)
            or max(err, defect) < 1e-10
            or it == (11 if border else 5)
        ):
            break
        y -= lu.solve(np.r_[primal, dual].astype(float))
    if not (err < 1e-8 and defect < 1e-8 and u @ force > 0):
        raise ValueError("unresolved mixed system")
    return dict(
        **({"schur": lu.info} if border else {}),
        free_dofs=len(f),
        auxiliary_variables=len(aux),
        mixed_faces=len(factors),
        internal_energy_n_mm=float((u @ (k @ u) + np.linalg.norm(b @ u) ** 2) / 2),
        applied_force_n=force.reshape(-1, 3)[:base].sum(0).tolist(),
        relative_residual=err,
        auxiliary_residual=defect,
        reaction_force_n=r.reshape(-1, 3)[:base].sum(0).astype(float).tolist(),
    ), u


def enrich_transverse(cells, parents):
    from affine_space import rule, basis, prepare

    uv, _ = rule(5, 2)
    count = 0
    for c in cells:
        mid = np.linalg.inv(basis(c, np.full((1, 3), 0.5))[2])[0]
        degree = np.array(c["field_degrees"])
        for k in range(3):
            for side in (0, 1):
                j = basis(c, np.insert(uv, k, side, axis=1))[2]
                if collapsed(
                    np.linalg.norm(np.linalg.inv(j)[:, k], axis=1),
                    np.linalg.norm(mid[k]),
                ):
                    degree[k] += 1
                    count += 1
                    break
        if np.any(degree != c["field_degrees"]):
            prepare(parents[c["native_parent_id"]], c, degree)
    print("enriched axes", count, flush=True)
    return count
