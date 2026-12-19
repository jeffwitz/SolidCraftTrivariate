"""Rebuild the archived crossing; solve only from geometry and the job."""

from pathlib import Path
import json
import sys
import numpy as np
from scipy import sparse
from atlas import boxes
import affine_space as af
from cubic_net import need
from offset_layers import build
from trace_lift import stiffness
from trace_kernel import kernel
from solve import solve


def example(pitch):
    body, cs, job = boxes()
    parents = {p["id"]: p for p in body["parents"]}
    for i, c in enumerate(cs):
        c["index"] = i
        af.prepare(parents[c["native_parent_id"]], c, 3)
    pairs = list(af.face_pairs(body, cs))
    walls = {}
    for tag in {r["feature"] for r in body["boundary_regions"]}:
        for c, k, s in af.boundary(body, cs, tag):
            face = c["index"], k, s
            need(face not in walls, "duplicate wall")
            walls[face] = tag
    need(len(walls) + 2 * len(pairs) == 6 * len(cs), "cover")
    return cs, pairs, walls, job, build(cs, pairs, walls, pitch)


def conditions(walls, job, result):
    spans, P, _, children, layout, _, _ = result
    (support,) = job["supports"]
    (load,) = job["loads"]
    need(support["components"] == [0, 1, 2], "full clamp only")
    uv, w = af.rule(job["order"], 2)
    fixed = []
    rhs = np.zeros(P.shape[0])
    for (i, k, s), tag in walls.items():
        ids = children[i]
        if layout.get(i) == k:
            ids = [ids[-1 if s else 0]]
        for j in ids:
            c = spans[j]
            if tag == support["select"]["feature"]:
                fixed.extend(af.face_ids(c, k, s).ravel())
            if tag == load["select"]["feature"]:
                N, _, J = af.basis(c, np.insert(uv, k, s, axis=1))
                dA = np.linalg.norm(
                    np.cross(J[:, :, (k + 1) % 3], J[:, :, (k + 2) % 3]), axis=1
                )
                rhs[c["scalar_dofs"]] += N.T @ (w * dA)
    need(fixed and rhs.sum() > 0, "missing boundary data")
    # Positive trace: remove every coefficient active on the clamp.
    keep = np.setdiff1d(np.arange(P.shape[1]), P[fixed].indices)
    M = P[:, keep]
    rails = af.compatibility(spans, P.shape[0])
    if rails.shape[0]:
        M = M @ kernel(rails @ M, 1e-9, spectral=False)
        need(abs(rails @ M).max() < 1e-7, "rail constraint")
    need(M[fixed].nnz == 0, "clamp constraint")
    return M, np.outer(rhs, load["vector_mpa"])


def assemble(spans, M, mat, q):
    n = 3 * M.shape[1]
    K = sparse.csr_matrix((n, n))
    volume = 0.0
    rows, cols, data = [], [], []
    for j, c in enumerate(spans):
        m = M[c["scalar_dofs"]]
        active = np.unique(m.indices)
        T = m[:, active].toarray()
        local = 0.0
        for x, w in af.integration(c, q):
            _, d, J = af.basis(c, x)
            dw = w * np.linalg.det(J)
            need(np.all(dw > 0), "bad orientation")
            volume += dw.sum()
            local += stiffness(T.T @ d @ np.linalg.inv(J), dw, mat)
        ids = (3 * active[:, None] + np.arange(3, dtype=np.int32)).ravel()
        rows.append(np.repeat(ids, len(ids)))
        cols.append(np.tile(ids, len(ids)))
        data.append(local.ravel())
        if len(rows) >= 128 or j == len(spans) - 1:
            K += sparse.coo_matrix(
                (np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                shape=K.shape,
            ).tocsr()
            rows, cols, data = [], [], []
    return (K + K.T) * 0.5, volume


def run(spans, M, rhs, mat, q):
    K, volume = assemble(spans, M, mat, q)
    print("assembled", q, volume, K.shape, K.nnz, flush=True)
    b = (M.T @ rhs).ravel()
    x = solve(K, b)
    relative = np.linalg.norm(K @ x - b) / np.linalg.norm(b)
    need(
        np.isfinite(relative) and relative < 1e-8 and x @ b > 0,
        "unresolved loaded system",
    )
    u = M @ x.reshape(-1, 3)
    record = dict(
        order=q,
        volume_mm3=volume,
        free_dofs=len(x),
        energy_n_mm=x @ b / 2,
        load_n=rhs.sum(axis=0).tolist(),
        relative_residual=relative,
    )
    print(record, flush=True)
    Path(f"q{q}.json").write_text(json.dumps(record, allow_nan=False))
    np.save(f"u{q}.npy", u)


if __name__ == "__main__":
    _, pairs, walls, job, result = example(float(sys.argv[1]))
    print(result[-1], flush=True)
    M, rhs = conditions(walls, job, result)
    print("constrained", M.shape, flush=True)
    for q in map(int, sys.argv[2:]):
        run(result[0], M, rhs, job["material"], q)
