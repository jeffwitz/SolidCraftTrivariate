"""Independent SolidCraft STEP to quadratic tetrahedra, no IGA data."""

import json
import sys
import numpy as np
from netgen.occ import OCCGeometry
import ngsolve as ng
from parts import part
from pathlib import Path

ng.SetNumThreads(3)


def run(
    k,
    h,
    degree=2,
    shoulder=False,
    wall=False,
    opening=None,
    local=None,
    short=None,
    level=None,
):
    if level:
        if k.startswith("rim-"):
            from spline_body import verify
            from spline_face import classify
            from spline_cases import probes
        elif k in ("diameter", "chord"):
            from cross_body import verify
            from cross_sites import classify, probes
        else:
            from level_body import verify
            from level_sites import classify, probes

        d = verify(k)
    else:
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
    if level:
        classify(shape, d, level)
    if opening:
        walls = [
            face
            for face in shape.faces
            if 0 < face.center[2] < d["H"]
            and all(
                1e-7 < face.center[i] < size - 1e-7
                for i, size in enumerate((d["L"], d["D"]))
            )
        ]
        assert len(walls) == sum(map(len, d["loops"][1:])), len(walls)
        for face in walls:
            face.maxh = opening
            if short and 2 * face.mass <= d["H"] ** 2:
                face.maxh = short
                for e in face.edges:
                    e.maxh = short
    if shoulder:
        rim = [
            e
            for e in shape.edges
            if abs(e.center[2] - d["H"]) < 1e-7
            and abs(e.mass - 2 * np.pi * d["r"]) < 1e-7
        ]
        assert rim
        for e in rim:
            e.maxh = h
    if wall:
        for face in shape.faces:
            if d["H"] < face.center[2] < end - 1e-7:
                face.maxh = 1.2
        for e in shape.edges:
            if abs(e.center[2] - end) < 1e-7:
                e.maxh = 1.2
    if local:
        from netgen.meshing import MeshingParameters

        if not level:
            from cycle_sites import probes

        mp = MeshingParameters(maxh=h, grading=0.4)
        for point in probes(k):
            mp.RestrictH(*point, local)
        mesh = ng.Mesh(OCCGeometry(shape).GenerateMesh(mp))
    else:
        mesh = ng.Mesh(
            OCCGeometry(shape).GenerateMesh(maxh=3.5 if shoulder else h, grading=0.4)
        )
    mesh.Curve(degree)
    assert (
        mesh.GetBoundaries().count("end") == mesh.GetBoundaries().count("clamp") == 1
    ), mesh.GetBoundaries()
    V = ng.VectorH1(mesh, order=degree, dirichlet="clamp")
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
    for name in ["z"] if level or k.startswith("M") else ["x", "z"]:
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
        if shoulder or opening or level:
            from shoulder_fields import sites, fields

            points = [mesh(*map(float, p)) for p in sites(k)]
            grad = ng.Grad(sol)
            row.update(
                fields(
                    k,
                    [sol(p) for p in points],
                    np.array([grad(p) for p in points]).reshape(-1, 3, 3),
                )
            )
            row["degree"] = degree
            if opening:
                row["opening"] = opening
            tag = "wall" if wall else f"{degree}-{h}"
            if local:
                row["local"] = local
                tag = f"probe-{local}"
            if short:
                row["short"] = short
                tag = "short"
            Path(f"{k}-fem-{tag}.json").write_text(json.dumps(row, allow_nan=False))
            return
        with open(k + ".fem.jsonl", "a") as out:
            print(json.dumps(row), file=out)


for k in sys.argv[1:]:
    if k == "rim-concave-inside:reference":
        with ng.TaskManager():
            run(k.split(":")[0], 3.5, 3, local=0.6, level=0.85)
        continue
    if k == "chord:reference":
        with ng.TaskManager():
            run("chord", 3.5, 3, local=0.6, level=0.85)
        continue
    if (k.startswith("rim-") and k.endswith(":level")) or k in (
        "pocket:level",
        "boss:level",
        "diameter:level",
        "chord:level",
    ):
        for h, local, rim in [(5, 1.25, 1.5), (4, 0.85, 1)]:
            with ng.TaskManager():
                run(k.split(":")[0], h, 3, local=local, level=rim)
        continue
    if k in ("M6:local", "M7:local", "M8:local"):
        from independent_layout import verify_body

        case = k.split(":")[0]
        verify_body(case)
        for size in (None, 0.9):
            with ng.TaskManager():
                run(case, 10, 3, opening=4.5, local=1.5, short=size)
        continue
    if k == "M5:short":
        from independent_layout import verify_body

        verify_body("M5")
        with ng.TaskManager():
            run("M5", 10, 3, opening=4.5, local=1.5, short=0.9)
        continue
    if k.endswith(":independent"):
        from independent_layout import verify_body

        case = k.split(":")[0]
        verify_body(case)
        for size in (2.0, 1.5):
            with ng.TaskManager():
                run(case, 10, 3, opening=4.5, local=size)
        continue
    if k == "M:final":
        with ng.TaskManager():
            run("M", 10, 3, opening=4.5, local=1.5)
        continue
    if k == "M:probes":
        for local in [2.5, 2.0]:
            with ng.TaskManager():
                run("M", 10, 3, opening=4.5, local=local)
        continue
    if k.endswith(":cycle"):
        for degree, h, opening in [(2, 10, 5), (2, 8, 3.8), (2, 6, 2.7), (3, 10, 4.5)]:
            with ng.TaskManager():
                run(k.split(":")[0], h, degree, opening=opening)
        continue
    if k.endswith(":wall"):
        with ng.TaskManager():
            run(k.split(":")[0], 0.45, 2, True, True)
        continue
    if k.endswith(":shoulder"):
        for degree, h in [(2, 1.2), (2, 0.75), (2, 0.45), (3, 0.75)]:
            with ng.TaskManager():
                run(k.split(":")[0], h, degree, True)
        continue
    if ":" in k:
        case, size = k.split(":")
        with ng.TaskManager():
            run(case, float(size))
        continue
    Path(k + ".fem.jsonl").write_text("")
    for h in {"B": [6, 4, 2.5], "S": [5, 3.5, 2.25], "M": [16, 11, 8]}[k[0]]:
        with ng.TaskManager():
            run(k, h)
