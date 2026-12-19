"""Independent continuous quadratic tetrahedral reference. No pressure RHS."""

import sys
import json
from pathlib import Path
import ngsolve as n
from netgen.read_gmsh import ReadGmsh
import numpy as np
import direct
from elevate import gradient
from skin import in_skin, CORE, SKIN, NU, TRAVEL, require


def geometry(name):
    m = n.Mesh(ReadGmsh(name + ".msh"))
    print("mesh", m.ne, m.GetMaterials(), set(m.GetBoundaries()), flush=True)
    phase = m.MaterialCF({"skin": 1.0, "core": 0.0})
    top = m.Boundaries("end")
    base = m.Boundaries("base")
    geom = dict(
        volume=n.Integrate(1, m, order=6),
        skin=n.Integrate(phase, m, order=6),
        area=n.Integrate(1, m, definedon=top, order=6),
        base=n.Integrate(1, m, definedon=base, order=6),
    )
    print(geom, flush=True)
    p = np.load("probes.npz")["xyz"].reshape(-1, 3)
    mp = m(*p.T)
    require(
        (mp["nr"] >= 0).all() and np.max(np.abs(n.CF((n.x, n.y, n.z))(mp) - p)) < 1e-6,
        "missing station",
    )
    flags = phase(mp).ravel() > 0.5
    print(
        "skin points", flags.sum(), "mismatch", np.sum(flags != in_skin(p)), flush=True
    )
    require(
        np.array_equal(flags, in_skin(p)) and flags.sum() == len(p) // 2,
        "station phase",
    )
    ref = json.loads(Path("sizes9.json").read_text())
    for key in ("volume", "skin", "area"):
        require(
            abs(geom[key] / ref[key] - 1) <= (0.01 if key == "skin" else 0.001),
            "incorrect " + key,
        )
    return m, phase, geom, mp


def solve(name):
    mesh, phase, geom, mp = geometry(name)
    E = CORE + (SKIN - CORE) * phase

    def stress(u):
        jac = gradient(u)
        e = 0.5 * (jac + jac.trans)
        return E / (1 + NU) * (e + NU / (1 - 2 * NU) * n.Trace(e) * n.Id(3))

    H = n.H1(mesh, order=2, dirichlet="base")
    V = n.FESpace([H] * 3)
    g = n.GridFunction(V)
    top = mesh.Boundaries("end")
    u, v = V.TnT()
    a = n.BilinearForm(
        n.InnerProduct(stress(u), gradient(v)) * n.dx(bonus_intorder=2), symmetric=True
    )
    free = np.array(V.FreeDofs())
    sel = np.zeros(len(free), bool)
    sel[-H.ndof :] = np.array(H.GetDofs(top))
    require(sel.any() and free[sel].all(), "top restriction")
    free[sel] = False
    g.components[2].Set(TRAVEL, definedon=top)
    z = g.vec.FV().NumPy()
    z[~sel] = 0.0
    print("free", free.sum(), "top", sel.sum(), flush=True)
    a.Assemble()
    rhs = g.vec.CreateVector()
    rhs.data = -a.mat * g.vec
    idx, x = direct.solve(a.mat, rhs, free)
    z[idx] = x
    r = g.vec.CreateVector()
    r.data = a.mat * g.vec
    force = r.FV().NumPy()
    energy = 0.5 * n.InnerProduct(g.vec, r)
    trace = n.Integrate((g.components[2] - TRAVEL) ** 2, mesh, definedon=top, order=8)
    ds = np.sqrt(trace / geom["area"]) / abs(TRAVEL)
    base = ~(free | sel)
    R = []
    for i in range(3):
        test = n.GridFunction(V)
        test.components[i].Set(1.0)
        w = test.vec.FV().NumPy()
        R.append(w[base] @ force[base])
    reaction = w[sel] @ force[sel]
    res = np.linalg.norm(force[free]) / np.linalg.norm(rhs.FV().NumPy()[free])
    bal = np.linalg.norm(np.array(R) + [0, 0, reaction]) / abs(reaction)
    data = dict(
        **geom,
        tets=mesh.ne,
        free=int(free.sum()),
        residual=res,
        energy=energy,
        reaction=reaction,
        bottom=R,
        trace=ds,
        balance=bal,
    )
    print(data, flush=True)
    np.save(name + "-fem.npy", z)
    Path(name + ".json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    np.save(name + "-stress.npy", stress(g)(mp).reshape(2, 2, -1, 3, 3))


if __name__ == "__main__":
    n.SetNumThreads(3)
    with n.TaskManager():
        solve(sys.argv[1])
