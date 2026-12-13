"""Independent, fixed tutorial diagnostic. Run with gmsh and scikit-fem."""

import json
import gmsh as g
import numpy as np
from skfem import MeshTet, Basis, ElementVector, ElementTetP2, LinearForm, asm
from skfem.models.elasticity import linear_elasticity, lame_parameters
from scipy.sparse.linalg import spsolve


def mesh(h, *, local=None):
    g.initialize()
    try:
        g.option.setNumber("General.Terminal", 0)
        g.option.setNumber("General.NumThreads", 1)
        m = g.model
        occ = m.occ
        base = occ.addBox(0, 0, 0, 8, 8, 7.2)
        tool = occ.addCylinder(4, 4, 5.4, 0, 0, 2, 1)
        (part,) = occ.cut([(3, base)], [(3, tool)])[0]
        occ.synchronize()
        (rim,) = [
            e
            for dim, e in m.getEntities(1)
            if m.getType(dim, e) == "Circle"
            and np.isclose(occ.getCenterOfMass(dim, e)[2], 7.2)
        ]
        (solid,) = occ.fillet([part[1]], [rim], [0.0625])
        occ.synchronize()
        volume = occ.getMass(*solid)
        if local is not None:
            quarter = occ.addBox(4, 4, -1, 5, 5, 10)
            occ.intersect([solid], [(3, quarter)])
            occ.synchronize()

        def size(dim, tag, x, y, z, lc):
            r = np.hypot(x - 4, y - 4)
            distance = np.hypot(r - 1, max(5.4 - z, 0, z - 7.2))
            if local is not None:
                floor = np.hypot(r - 1, z - 5.4)
                lip = abs(np.hypot(r - 1.0625, z - 7.1375) - 0.0625)
                return min(
                    h, local + 0.55 * distance, local / 3 + 0.48 * min(floor, lip)
                )
            return min(h, h * 0.25 + 0.6 * distance)

        m.mesh.setSizeCallback(size)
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
        ), volume
    finally:
        g.finalize()


def probe(space, u):
    point = np.array([4.0, 3.0, 2.7])[:, None]
    step = 1e-5
    delta = step * np.eye(3)
    samples = np.hstack((point + delta, point - delta))
    if len(set(space.mesh.element_finder()(*samples))) != 1:
        return None
    values = space.interpolator(u)(samples)
    grad = (values[:, :3] - values[:, 3:]) / (2 * step)
    strain = (grad + grad.T) / 2
    _, mu = lame_parameters(70000, 0.33)
    dev = 2 * mu * (strain - np.eye(3) * np.trace(strain) / 3)
    return float(np.sqrt(1.5 * (dev**2).sum()))


def solve(h, output=None):
    t, volume = mesh(h)
    space = Basis(t, ElementVector(ElementTetP2()), intorder=2)
    print(h, t.nelements, space.N, flush=True)
    fixed = space.get_dofs(lambda x: np.isclose(x[2], 0)).all()
    top = t.facets_satisfying(lambda x: np.isclose(x[2], 7.2), boundaries_only=True)
    fb = space.boundary(top, intorder=3)

    @LinearForm
    def load(v, w):
        return -v[2]

    f = asm(load, fb)
    k = asm(linear_elasticity(*lame_parameters(70000, 0.33)), space)
    free = space.complement_dofs(fixed)
    u = np.zeros(space.N)
    u[free] = spsolve(k[free][:, free].tocsc(), f[free], permc_spec="MMD_AT_PLUS_A")
    res = k @ u - f
    if output is not None:
        np.savez(output, points=t.p, cells=t.t, u=u)
    print(
        json.dumps(
            dict(
                size=h,
                probe_mpa=probe(space, u),
                free=len(free),
                occ_volume=volume,
                volume=space.dx.sum(),
                area=fb.dx.sum(),
                fz=f.sum(),
                reaction=res[fixed].sum(),
                energy=u @ f / 2,
                mean_z=-u @ f / fb.dx.sum(),
                residual=np.linalg.norm(res[free]) / np.linalg.norm(f),
            )
        ),
        flush=True,
    )


if __name__ == "__main__":
    for spacing in [1.0, 0.65]:
        solve(spacing)
