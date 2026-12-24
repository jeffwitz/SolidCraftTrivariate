"""Independent SolidCraft STEP to quadratic tetrahedra, no IGA data."""

import json
import sys
import numpy as np
from netgen.occ import OCCGeometry
import ngsolve as ng
from parts import part
from pathlib import Path

ng.SetNumThreads(3)


def run(k, h):
    d = part(k)
    occ = OCCGeometry(k + ".step")
    assert len(occ.shape.solids) == 1 and abs(occ.shape.mass / d["V"] - 1) < 1e-6
    end = d["L"] if k.startswith("M") else d["H"] + d["h"]
    ax = 0 if k.startswith("M") else 2
    shape = occ.shape
    for face in shape.faces:
        p = face.center[ax]
        face.name = (
            "clamp" if abs(p) < 1e-7 else "end" if abs(p - end) < 1e-7 else "free"
        )
    mesh = ng.Mesh(OCCGeometry(shape).GenerateMesh(maxh=h, grading=0.4))
    mesh.Curve(2)
    assert (
        mesh.GetBoundaries().count("end") == mesh.GetBoundaries().count("clamp") == 1
    ), mesh.GetBoundaries()
    V = ng.VectorH1(mesh, order=2, dirichlet="clamp")
    u, v = V.TnT()
    mu = 210000 / 2.6
    lam = mu * 0.6 / 0.4

    def eps(t):
        return ng.Sym(ng.Grad(t))

    A = ng.BilinearForm(V, symmetric=True)
    A += (
        2 * mu * ng.InnerProduct(eps(u), eps(v)) + lam * ng.div(u) * ng.div(v)
    ) * ng.dx(bonus_intorder=2)
    A.Assemble()
    inv = A.mat.Inverse(V.FreeDofs(), inverse="sparsecholesky")
    area = ng.Integrate(ng.CF(1), mesh, definedon=mesh.Boundaries("end"))
    volume = ng.Integrate(ng.CF(1), mesh)
    base = dict(
        case=k,
        h=h,
        step=occ.shape.mass,
        volume=volume,
        area=area,
        ndof=V.FreeDofs().NumSet(),
        tet=mesh.ne,
    )
    x, y, z = ng.x, ng.y, ng.z
    virtual = []
    for mode in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, -z, y), (z, 0, -x), (-y, x, 0)]:
        w = ng.GridFunction(V)
        w.Set(ng.CF(mode))
        virtual.append(w.vec.FV().NumPy().copy())
    modes = np.array(virtual)
    fixed = np.array([not b for b in V.FreeDofs()])
    for name in ["z"] if k.startswith("M") else ["x", "z"]:
        f = ng.LinearForm(V)
        f += ng.InnerProduct(
            v, ng.CF((1, 0, 0) if name == "x" else (0, 0, -1))
        ) * ng.ds("end", bonus_intorder=4)
        f.Assemble()
        sol = ng.GridFunction(V)
        sol.vec.data = inv * f.vec
        res = f.vec.CreateVector()
        res.data = A.mat * sol.vec - f.vec
        work = ng.InnerProduct(sol.vec, f.vec)
        ext = modes @ f.vec.FV().NumPy()
        reaction = modes[:, fixed] @ res.FV().NumPy()[fixed]
        row = dict(
            **base,
            load=name,
            work=work,
            external=ext.tolist(),
            reaction=reaction.tolist(),
        )
        print(json.dumps(row), flush=True)
        with open(k + ".fem.jsonl", "a") as out:
            print(json.dumps(row), file=out)


for k in sys.argv[1:]:
    if ":" in k:
        case, size = k.split(":")
        with ng.TaskManager():
            run(case, float(size))
        continue
    Path(k + ".fem.jsonl").write_text("")
    for h in {"B": [6, 4, 2.5], "S": [5, 3.5, 2.25], "M": [16, 11, 8]}[k[0]]:
        with ng.TaskManager():
            run(k, h)
