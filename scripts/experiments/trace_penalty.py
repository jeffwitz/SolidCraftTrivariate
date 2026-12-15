"""Negative/control trial: physically scaled gradient jump penalty."""

from trace_lift import geometry, mismatch, plan
from trace_solve import solve
from itertools import product
from pathlib import Path
import numpy as np
from scipy import sparse
import json, sys


def penalty(folder, order=7):
    def read(key):
        return json.loads((folder / (key + ".json")).read_bytes())

    sol = read("auto")
    cells = sol["sampled_cells"]
    mat = read("job")["material"]
    mu = mat["young_mpa"] / (2 * (1 + mat["poisson"]))
    parents, plans = plan(read("feature")["body"], sol)
    r, w = np.polynomial.legendre.leggauss(order)
    uv = np.array(list(product((r + 1) / 2, repeat=2)))
    weights = np.outer(w, w).ravel() / 4
    rows = []
    cols = []
    vals = []
    for i, faces in plans.items():
        for face in faces:
            k, s, j, l, t, src, flip = face
            a, b = cells[i], cells[j]
            x = np.insert(uv, k, s, axis=1)
            y = np.empty_like(x)
            y[:, l] = t
            y[:, src] = np.where(flip, 1 - uv, uv)
            jac = geometry(parents, a, x)
            da = np.linalg.norm(np.linalg.inv(jac)[:, k], axis=1)
            db = np.linalg.norm(np.linalg.inv(geometry(parents, b, y))[:, l], axis=1)
            area = np.linalg.det(jac) * da
            scale = 2 * mu * area * weights * da**2 / (da + db)
            m = mismatch(parents, cells, i, face, uv)
            ids = a["scalar_dofs"] + b["scalar_dofs"]
            rows.append(np.repeat(ids, len(ids)))
            cols.append(np.tile(ids, len(ids)))
            vals.append((m.T @ (scale[:, None] * m)).ravel())
    n = 1 + max(max(c["scalar_dofs"]) for c in cells)
    p = sparse.coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(n, n),
    ).tocsr()
    return sparse.kron(p, sparse.eye(3), format="csr")


if __name__ == "__main__":
    root = Path(sys.argv[1])
    op = penalty(root)
    for gamma in sys.argv[2:]:
        solve(root, "auto", extension=(op * float(gamma), {}, "penalty" + gamma))
