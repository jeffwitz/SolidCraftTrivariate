"""Assemble all volume blocks and the service load before opening the oracle."""

import json
from pathlib import Path
import sys
import numpy as np
from scipy import sparse
from domain import surfaces, af
from full_jet_field import Field
from trace_lift import stiffness
from sparse_spd import factor


def rule(q, dim):
    t, w = np.polynomial.legendre.leggauss(q)
    return af.grid(*[(1 + t) / 2] * dim), af.grid(*[w / 2] * dim).prod(1)


def measure(field):
    clamp, load = surfaces(field.body, field.cells, field.job)
    t, w = rule(16, 2)
    rhs = np.zeros(field.n)
    area = 0
    height = None
    for faces in (clamp, load):
        for i, k, s in faces:
            c = field.cells[i]
            v, _, J = af.basis(c, np.insert(t, k, s, axis=1))
            x = v @ c["field_xyz"]
            ids, a, _ = field.eval(i, x)
            if faces is clamp:
                if abs(a).max() > 1e-8:
                    raise ValueError("clamp trace")
                continue
            if height is None:
                height = x[0, 2]
            if abs(x[:, 2] - height).max() > 1e-9:
                raise ValueError("nonplanar end")
            dA = w * np.linalg.norm(
                np.cross(J[:, :, (k + 1) % 3], J[:, :, (k + 2) % 3]), axis=1
            )
            area += dA.sum()
            rhs[ids] += a.T @ dA
    traction = np.array(field.job["loads"][0]["vector_mpa"])
    return np.outer(rhs, traction).ravel(), area, area * traction, height


def blocks(field, q, height):
    t, w = rule(q, 3)
    mat = field.job["material"]
    size = 3 * field.n
    K = sparse.csr_matrix((size, size))
    lift = np.zeros((3, size))
    volume = 0
    rows = []
    cols = []
    coeff = []
    for i, c in enumerate(field.cells):
        v, _, J = af.basis(c, t)
        weights = np.linalg.det(J) * w
        if not np.all(weights > 0):
            raise ValueError("orientation")
        volume += weights.sum()
        ids, _, grad = field.eval(i, v @ c["field_xyz"])
        # Cross-work with the virtual support lift 1-Z/H, zero on the load.
        G = np.zeros((len(t), 1, 3))
        G[:, 0, 2] = -1 / height
        local = stiffness(np.concatenate([G, grad], axis=1), weights, mat)
        ii = (3 * ids[:, None] + np.arange(3)).ravel().astype(np.int32)
        lift[:, ii] += local[:3, 3:]
        rows.append(np.repeat(ii, len(ii)))
        cols.append(np.tile(ii, len(ii)))
        coeff.append(local[3:, 3:].ravel())
        if len(rows) >= 50 or i == len(field.cells) - 1:
            K += sparse.coo_matrix(
                (np.concatenate(coeff), (np.concatenate(rows), np.concatenate(cols))),
                shape=K.shape,
            ).tocsr()
            rows.clear()
            cols.clear()
            coeff.clear()
    return (K + K.T) * 0.5, lift, volume


def solve(K, b):
    if not np.all(K.diagonal() > 0):
        raise ValueError("nonpositive diagonal")
    D = 1 / np.sqrt(K.diagonal())
    upper = sparse.triu(K.multiply(D).multiply(D[:, None]), format="csr")
    upper.sort_indices()
    x = np.empty_like(b)
    factor(upper, b * D, x)
    return x * D


def run(field, q, rhs, area, force, height):
    K, lift, volume = blocks(field, q, height)
    print(
        "q",
        q,
        "volume",
        volume,
        "K",
        K.shape,
        K.nnz,
        "diagonal range",
        K.diagonal().min(),
        K.diagonal().max(),
        flush=True,
    )
    u = solve(K, rhs)
    res = np.linalg.norm(K @ u - rhs) / np.linalg.norm(rhs)
    energy = 0.5 * u @ rhs
    result = dict(
        volume_mm3=volume,
        area_mm2=area,
        free_dofs=len(u),
        relative_residual=res,
        strain_energy_n_mm=energy,
        applied_force_n=force.tolist(),
        reaction_force_n=(lift @ u).tolist(),
    )
    print(result, flush=True)
    np.save(f"u{q}.npy", u.reshape(-1, 3))
    Path(f"q{q}.json").write_text(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    field = Field()
    args = measure(field)
    print("area", args[1], flush=True)
    for q in map(int, sys.argv[1:]):
        run(field, q, *args)
