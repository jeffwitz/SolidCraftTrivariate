"""Symmetric locally graded independent FEM on the tutorial pocket."""

import json
from pathlib import Path
import sys
import numpy as np
from cvxopt import cholmod, matrix, spmatrix
from skfem import Basis, ElementVector, ElementTetP2, LinearForm, asm
from skfem.models.elasticity import linear_elasticity, lame_parameters
from tutorial_pocket_fem import mesh


def solve(folder, h):
    t, volume = mesh(0.65, local=h)
    space = Basis(t, ElementVector(ElementTetP2()), intorder=2)
    print("quarter", h, t.nelements, space.N, flush=True)
    clamp = space.get_dofs(lambda x: np.isclose(x[2], 0)).all()
    fixed = np.unique(
        np.concatenate(
            [clamp]
            + [
                space.get_dofs(lambda x: np.isclose(x[a], 4)).all([f"u^{a + 1}"])
                for a in range(2)
            ]
        )
    )
    top = t.facets_satisfying(lambda x: np.isclose(x[2], 7.2), boundaries_only=True)
    fb = space.boundary(top, intorder=3)

    @LinearForm
    def load(v, w):
        return -v[2]

    f = asm(load, fb)
    k = asm(linear_elasticity(*lame_parameters(70000, 0.33)), space)
    free = space.complement_dofs(fixed)
    u = np.zeros(space.N)
    sub = k[free][:, free].tocoo()
    a = spmatrix(sub.data, sub.row.astype("int64"), sub.col.astype("int64"), sub.shape)
    del sub
    rhs = matrix(f[free])
    cholmod.linsolve(a, rhs)
    u[free] = np.asarray(rhs).ravel()
    res = k @ u - f
    data = dict(
        h=h,
        quarter_tets=t.nelements,
        quarter_free=len(free),
        occ_volume=volume,
        volume=4 * space.dx.sum(),
        area=4 * fb.dx.sum(),
        fz=4 * f.sum(),
        reaction=4 * res[clamp[clamp % 3 == 2]].sum(),
        energy=2 * (u @ f),
        mean_z=-u @ f / fb.dx.sum(),
        residual=np.linalg.norm(res[free]) / np.linalg.norm(f),
    )
    print(json.dumps(data), flush=True)
    folder.mkdir(exist_ok=True, parents=True)
    (folder / "metrics.json").write_text(json.dumps(data))
    np.savez(folder / "fem.npz", points=t.p, cells=t.t, u=u)


if __name__ == "__main__":
    solve(Path(sys.argv[1]), float(sys.argv[2]))
