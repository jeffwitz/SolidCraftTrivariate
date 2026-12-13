"""Independent 3D quadratic tetrahedral shaft solve and section sampling."""

from pathlib import Path
import sys
import json
import gmsh as g
import numpy as np
from scipy.special import j1, jn_zeros
from scipy.spatial import cKDTree
from skfem import Basis, MeshTet, ElementTetP2, ElementVector, LinearForm, asm
from skfem.models.elasticity import lame_parameters, linear_elasticity
from cvxopt import spmatrix, matrix, cholmod


def mesh(h):
    g.initialize()
    try:
        g.option.setNumber("General.Terminal", 0)
        g.option.setNumber("General.NumThreads", 1)
        m = g.model
        m.occ.addCylinder(0, 0, 0, 0, 0, 12, 5)
        m.occ.synchronize()
        m.mesh.setSizeCallback(lambda *args: h)
        g.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        g.option.setNumber("Mesh.MeshSizeFromPoints", 0)
        m.mesh.generate(3)
        ids, coords, _ = m.mesh.getNodes()
        kinds, _, elems = m.mesh.getElements(3)
        assert list(kinds) == [4]
        ix = np.empty(int(ids.max()) + 1, dtype=int)
        ix[ids] = np.arange(len(ids))
        return MeshTet(
            coords.reshape(-1, 3).T.copy(), ix[elems[0]].reshape(-1, 4).T.copy()
        )
    finally:
        g.finalize()


def solve(root, h, t=None):
    if t is None:
        t = mesh(h)
    space = Basis(t, ElementVector(ElementTetP2()), intorder=2)
    fixed = space.get_dofs(lambda x: np.isclose(x[2], 0)).all()
    free = space.complement_dofs(fixed)
    top = t.facets_satisfying(lambda x: np.isclose(x[2], 12), boundaries_only=True)
    fb = space.boundary(top, intorder=8)
    k = jn_zeros(2, 1)[0] / 5

    @LinearForm
    def load(v, w):
        x, y, _ = w.x
        r = np.hypot(x, y)
        return (x * v[1] - y * v[0]) * (
            0.2 + 2 * np.divide(j1(k * r), r, out=np.full_like(r, k / 2), where=r > 0)
        )

    f = asm(load, fb)
    K = asm(linear_elasticity(*lame_parameters(70000, 0.33)), space)
    sub = K[free][:, free].tocoo()
    a = spmatrix(sub.data, sub.row.astype("int64"), sub.col.astype("int64"), sub.shape)
    rhs = matrix(f[free])
    cholmod.linsolve(a, rhs)
    u = np.zeros(space.N)
    u[free] = np.asarray(rhs).ravel()
    x, y, _ = space.doflocs[:, ::3]
    data = dict(
        cells=t.nelements,
        free_dofs=len(free),
        integrated_volume_mm3=space.dx.sum(),
        strain_energy_n_mm=u @ f / 2,
        relative_residual=np.linalg.norm((K @ u - f)[free]) / np.linalg.norm(f[free]),
        torque=x @ f[1::3] - y @ f[::3],
    )
    print(h, data, flush=True)
    (root / f"fem-{h}.json").write_text(json.dumps(data))
    np.savez(root / f"fem-{h}.npz", p=t.p, t=t.t, u=u)
    assert data["relative_residual"] < 1e-8


def sample(file, points):
    data = np.load(file)
    mesh = MeshTet(data["p"], data["t"])
    basis = Basis(
        mesh, ElementVector(ElementTetP2()), quadrature=(np.eye(4)[1:], np.ones(4))
    )
    field = basis.interpolate(data["u"])
    grad = field.grad.transpose(2, 3, 0, 1)
    u = np.full_like(points, np.nan)
    du = np.full((len(points), 3, 3), np.nan)
    tree = cKDTree(points)
    for i, verts in enumerate(mesh.p.T[mesh.t.T]):
        lo, hi = verts.min(0), verts.max(0)
        ix = np.array(
            tree.query_ball_point((lo + hi) / 2, np.linalg.norm(hi - lo) / 2 + 1e-10),
            int,
        )
        if not len(ix):
            continue
        bary = np.column_stack((points[ix], np.ones(len(ix)))) @ np.linalg.inv(
            np.column_stack((verts, np.ones(4)))
        )
        ok = bary.min(1) >= -1e-10
        idx = ix[ok]
        du[idx] = np.einsum("ni,ijk->njk", bary[ok], grad[i])
        # Exact for P2 along each segment from the first vertex.
        u[idx] = field[:, i, 0] + 0.5 * np.einsum(
            "ijk,ik->ij", grad[i, 0] + du[idx], points[idx] - verts[0]
        )
    lam, mu = lame_parameters(70000, 0.33)
    s = mu * (du + du.transpose(0, 2, 1)) + lam * np.trace(du, axis1=1, axis2=2)[
        :, None, None
    ] * np.eye(3)
    return u, s


if __name__ == "__main__":
    for h in [1.35, 1.0, 0.7]:
        solve(Path(sys.argv[1]), h)
