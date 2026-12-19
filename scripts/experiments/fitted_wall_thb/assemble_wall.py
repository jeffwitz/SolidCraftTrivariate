"""Elasticity on the full body with common leaf integration for the ladder."""

import numpy as np
from scipy import sparse
from full_jet_field import Field
from solve import stiffness, rule, measure, af
from wall_space import records


def assemble(field, items, height, n):
    mat = field.job["material"]
    K = sparse.csr_matrix((3 * n, 3 * n))
    lift = np.zeros((3, 3 * n))
    volume = 0.0
    rows = []
    cols = []
    coeff = []
    partial = []
    for i, local in items:
        v, _, J = af.basis(field.cells[i], local[0])
        weights = np.linalg.det(J) * local[1]
        if not np.all(weights > 0):
            raise ValueError("orientation")
        volume += weights.sum()
        ids, _, grad = field.eval(i, v @ field.cells[i]["field_xyz"])
        if len(local) > 2:
            index, extra = local[2](J)
            ids = np.r_[ids, index]
            grad = np.concatenate((grad, extra), axis=1)
        G = np.zeros((len(weights), 1, 3))
        G[:, 0, 2] = -1 / height
        block = stiffness(np.concatenate([G, grad], axis=1), weights, mat)
        ii = (3 * ids[:, None] + np.arange(3)).ravel().astype(np.int32)
        lift[:, ii] += block[:3, 3:]
        rows.append(np.repeat(ii, len(ii)))
        cols.append(np.tile(ii, len(ii)))
        coeff.append(block[3:, 3:].ravel())
        if len(rows) >= 32:
            partial.append(
                sparse.coo_matrix(
                    (
                        np.concatenate(coeff),
                        (np.concatenate(rows), np.concatenate(cols)),
                    ),
                    shape=K.shape,
                ).tocsr()
            )
            rows.clear()
            cols.clear()
            coeff.clear()
    if rows:
        partial.append(
            sparse.coo_matrix(
                (np.concatenate(coeff), (np.concatenate(rows), np.concatenate(cols))),
                shape=K.shape,
            ).tocsr()
        )
    while len(partial) > 1:
        partial = [sum(partial[i : i + 2]) for i in range(0, len(partial), 2)]
    return partial[0], lift, volume


def bulk():
    field = Field()
    rhs, area, force, height = measure(field)
    active = {a for i, j, s, sel in records()["pairs"] for a in (i, j)}
    for q in (10, 14):
        r = rule(q, 3)
        items = ((i, r) for i in range(len(field.cells)) if i not in active)
        k, lift, volume = assemble(field, items, height, field.n)
        print(q, volume, k.nnz, flush=True)
        sparse.save_npz(f"bulk{q}", k, compressed=False)
        np.savez(
            f"base{q}",
            lift=lift,
            volume=volume,
            rhs=rhs,
            area=area,
            force=force,
            height=height,
        )


if __name__ == "__main__":
    bulk()
