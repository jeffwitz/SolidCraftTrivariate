"""Independent STEP mesh, zero traction and imposed constant vertical travel."""

import json
from pathlib import Path
import numpy as np
import ngsolve as n
import fem
import direct
from elevate import gradient
from target import D


def main(space="P5"):
    mesh, V, g = fem.system(space)
    top = mesh.Boundaries("end")
    u, v = V.TnT()
    a = n.BilinearForm(
        n.InnerProduct(fem.stress(u, True), gradient(v)) * n.dx(bonus_intorder=2),
        symmetric=True,
    )
    free = np.array(V.FreeDofs())
    nz = V.components[2].ndof
    selected = np.zeros(len(free), bool)
    selected[-nz:] = np.array(V.components[2].GetDofs(top))
    assert selected.sum() > 0 and free[selected].all()
    free[selected] = False
    g.components[2].Set(D, definedon=top)
    z = g.vec.FV().NumPy()
    z[~selected] = 0.0
    area = n.Integrate(1, mesh, definedon=top, order=6)
    print("top dofs", selected.sum(), "free", free.sum(), "d", D, flush=True)
    a.Assemble()
    rhs = g.vec.CreateVector()
    rhs.data = -a.mat * g.vec
    print("assembled", flush=True)
    mask, val = direct.solve(a.mat, rhs, free)
    z[mask] = val
    r = g.vec.CreateVector()
    r.data = a.mat * g.vec
    force = r.FV().NumPy()
    energy = n.InnerProduct(r, g.vec) / 2
    lift = n.GridFunction(V)
    lift.components[2].Set(1.0)
    zz = lift.vec.FV().NumPy()
    reaction = force[selected] @ zz[selected]
    support = ~(free | selected)
    base = []
    for i in range(3):
        test = n.GridFunction(V)
        test.components[i].Set(1.0)
        base.append(force[support] @ test.vec.FV().NumPy()[support])
    residual = np.linalg.norm(force[free]) / np.linalg.norm(rhs.FV().NumPy()[free])
    err = np.sqrt(
        n.Integrate((g.components[2] - D) ** 2, mesh, definedon=top, order=8) / area
    ) / abs(D)
    out = dict(
        d=D,
        area=area,
        energy=energy,
        reaction=reaction,
        base=base,
        residual=residual,
        trace=err,
        free=int(free.sum()),
        balance=np.linalg.norm(np.array(base) + [0, 0, reaction]) / abs(reaction),
    )
    print(out, flush=True)
    np.save("platen-fem.npy", z)
    Path("platen-fem.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )
    xyz = np.load("probes.npz")["xyz"]
    p = xyz.reshape(-1, 3)
    mp = mesh(*p.T)
    assert (mp["nr"] >= 0).all() and np.max(
        np.abs(n.CF((n.x, n.y, n.z))(mp) - p)
    ) < 1e-6
    np.save("platen-stress.npy", fem.stress(g, True)(mp).reshape(*xyz.shape, 3))


if __name__ == "__main__":
    n.SetNumThreads(3)
    with n.TaskManager():
        main()
