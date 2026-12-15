"""Whole-solid finite elements. Only the native export determines the domain."""

import json
from pathlib import Path
import sys
import time

import ngsolve as n
from netgen.read_gmsh import ReadGmsh
import numpy as np


def stress(g, cubic=False):
    from elevate import gradient

    jac = gradient(g) if cubic else n.Grad(g)
    e = 0.5 * (jac + jac.trans)
    E, nu = 70000.0, 0.33
    return (E / (1 + nu)) * (e + nu / (1 - 2 * nu) * n.Trace(e) * n.Id(3))


def vm(s):
    d = s - n.Trace(s) / 3 * n.Id(3)
    return n.sqrt(1.5 * n.InnerProduct(d, d))


def system(name):
    if name.startswith("P"):
        from elevate import enrich

        mesh = n.Mesh(ReadGmsh("L" + name[1:] + ".msh"))
        fes = enrich(mesh)
        return mesh, fes, n.GridFunction(fes)
    mesh = n.Mesh(ReadGmsh(name + ".msh"))
    fes = n.VectorH1(mesh, order=2, dirichlet="base")
    return mesh, fes, n.GridFunction(fes)


def solve(name):
    start = time.monotonic()
    mesh, fes, g = system(name)
    u, v = fes.TnT()
    free = fes.FreeDofs()
    volume = n.Integrate(1, mesh, order=6)
    area = n.Integrate(1, mesh, definedon=mesh.Boundaries("end"), order=6)
    print("cells, dofs, V, A", mesh.ne, free.NumSet(), volume, area, flush=True)
    if abs(volume / 166928.99022 - 1) > 0.001 or abs(area / 3066.94784 - 1) > 0.001:
        raise ValueError("mesh geometry")
    from elevate import gradient

    cubic = name.startswith("P")
    a = n.BilinearForm(
        n.InnerProduct(stress(u, cubic), gradient(v) if cubic else n.Grad(v))
        * n.dx(bonus_intorder=2),
        symmetric=True,
    )
    f = n.LinearForm(-v[2] * n.ds("end", bonus_intorder=2))
    a.Assemble()
    f.Assemble()
    print("assembled", time.monotonic() - start, flush=True)
    import direct

    mask, values = direct.solve(a.mat, f.vec, free)
    g.vec.FV().NumPy()[mask] = values
    r = f.vec.CreateVector()
    r.data = a.mat * g.vec - f.vec
    project = n.Projector(free, True)
    residual = n.Norm(project * r) / n.Norm(project * f.vec)
    energy = n.InnerProduct(g.vec, f.vec) / 2
    test = n.GridFunction(fes)
    reaction = []
    load = []
    for v0 in np.eye(3):
        if cubic:
            for c, w in zip(test.components, v0):
                c.Set(float(w))
        else:
            test.Set(n.CF(tuple(v0)))
        reaction.append(n.InnerProduct(test.vec, r))
        load.append(n.InnerProduct(test.vec, f.vec))
    record = dict(
        tets=mesh.ne,
        free=free.NumSet(),
        volume=volume,
        area=area,
        residual=residual,
        energy=energy,
        load=load,
        reaction=reaction,
    )
    print(record, time.monotonic() - start, flush=True)
    if (
        residual > 1e-8
        or max(
            np.linalg.norm(np.array(load) + [0, 0, area]),
            np.linalg.norm(np.array(reaction) - [0, 0, area]),
        )
        > 1e-6 * area
    ):
        raise ValueError("equilibrium")
    np.save(name + ".npy", g.vec.FV().NumPy())
    Path(name + ".json").write_text(json.dumps(record, indent=2))
    sample_volume(name, mesh, g)


def sample_volume(name, mesh, g):
    points = mesh.MapToAllElements(n.IntegrationRule(n.ET.TET, 2), n.VOL)
    values = vm(stress(g, name.startswith("P")))(points).ravel()
    xyz = n.CF((n.x, n.y, n.z))(points)
    print("tet sample peak", values.max(), xyz[values.argmax()])
    np.savez(name + "-volume.npz", xyz=xyz, vm=values)


if __name__ == "__main__":
    n.SetNumThreads(4)
    with n.TaskManager():
        solve(sys.argv[1])
