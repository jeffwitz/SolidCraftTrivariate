"""Independent, rim-graded quadratic tetrahedra on the archived STEP solid."""

from hashlib import sha256
from pathlib import Path
import json
import math
import resource
import sys
import numpy as np
import gmsh as gm
import ngsolve as n
from netgen.read_gmsh import ReadGmsh
from mesh import repair, opening_size
from fem import stress
from elevate import gradient
from direct import solve
from reserve import checked, RESULTS
from rim_fem import strict_sites


def rebuild(step, file, h, openings, *, sizing=None):
    checked(step)
    gm.initialize()
    model = gm.model
    try:
        for k, v in [
            ("General.NumThreads", 1),
            ("General.Verbosity", 2),
            ("Mesh.MeshSizeExtendFromBoundary", 0),
            ("Mesh.MeshSizeFromPoints", 0),
            ("Mesh.Algorithm3D", 10),
            ("Mesh.MshFileVersion", 2.2),
        ]:
            gm.option.setNumber(k, v)
        model.occ.importShapes(str(step))
        model.occ.synchronize()
        (solid,) = model.getEntities(3)
        groups = {"base": [], "end": [], "free": []}
        faces = model.getEntities(2)
        bounds = np.array([model.getBoundingBox(*face) for face in faces])
        bottom, top = bounds[:, 2].min(), bounds[:, 5].max()
        for (_, tag), box in zip(faces, bounds):
            name = (
                "base"
                if box[5] < bottom + 1.0e-5
                else ("end" if box[2] > top - 1.0e-5 else "free")
            )
            groups[name].append(tag)
        for name, ids in groups.items():
            if not ids:
                raise ValueError("missing physical group")
            model.addPhysicalGroup(2, ids, name=name)
        model.addPhysicalGroup(3, [solid[1]], name="solid")
        # Get the outer platen rectangle from STEP vertices, not C5 stresses.
        pts = model.getBoundary(
            [(2, i) for i in groups["end"]],
            combined=False,
            oriented=False,
            recursive=True,
        )
        points = np.array([model.getValue(0, i, []) for _, i in pts])
        low = points.min(0)
        high = points.max(0)
        print("platen", low, high, flush=True)

        def size(dim, tag, x, y, z, lc):
            a = max(low[0] - x, x - high[0])
            b = max(low[1] - y, y - high[1])
            d = math.hypot(max(0, a), max(0, b), min(0, max(a, b)), z - high[2])
            background = opening_size(0.38, 3.55, x, y, z) if openings else 3.6
            return min(background, h + 0.32 * d, 2 * h + 0.35 * max(0, d - 2))

        model.mesh.setSizeCallback(size if sizing is None else sizing)
        model.mesh.generate(3)
        model.mesh.setOrder(2)
        tags, xyz, _ = model.mesh.getNodes()
        x = np.empty((int(max(tags)) + 1, 3))
        x[tags] = xyz.reshape(-1, 3)
        tet = model.mesh.getElementsByType(11)[1].reshape(-1, 10)
        print("elements, nodes", len(tet), len(tags), flush=True)
        repair(x, tet)
        for i in np.unique(tet[:, 4:]):
            model.mesh.setNode(int(i), x[i], [])
        gm.write(str(file))
        return len(tags), len(tet)
    finally:
        gm.finalize()


def probes(mesh, xyz):
    pts = xyz.reshape(-1, 3)
    mp = mesh(*pts.T)
    coords = n.CF((n.x, n.y, n.z))
    count = strict_sites(mesh, coords, mp, pts)
    b = np.column_stack([mp[k] for k in ("x", "y", "z")])
    lo = min(b.min(), (1 - b.sum(1)).min())
    err = np.linalg.norm(coords(mp) - pts, axis=1).max()
    if lo <= 1.0e-10 or err >= 1.0e-6:
        raise ValueError(("invalid location", lo, err))
    return mp, dict(reassigned=count, max_inverse_mm=err, min_barycentric=lo)


def system(root, tag, *, record_field=False):
    file = root / (tag + ".msh")
    mesh = n.Mesh(ReadGmsh(str(file)))
    xyz = np.load(root / "sites.npz")["xyz"]
    mp, info = probes(mesh, xyz)
    top = mesh.Boundaries("end")
    V = n.FESpace([n.H1(mesh, order=2, dirichlet="base")] * 3)
    volume = n.Integrate(1, mesh, order=6)
    area = n.Integrate(1, mesh, definedon=top, order=6)
    h = json.loads((RESULTS / "recipe-dirichlet/P4.json").read_text())
    free = np.array(V.FreeDofs())
    clamp = ~free
    info.update(
        volume=volume,
        area=area,
        tets=mesh.ne,
        mesh_sha256=sha256(file.read_bytes()).hexdigest(),
    )
    print(info, "free", free.sum(), flush=True)
    if (
        max(abs(volume / h["volume"] - 1), abs(area / h["area"] - 1)) > 1.0e-4
        or free.sum() > 1100000
    ):
        raise ValueError("control size or domain")
    sel = np.zeros(len(free), bool)
    sel[-V.components[2].ndof :] = np.array(V.components[2].GetDofs(top))
    if not sel.any() or not free[sel].all():
        raise ValueError("platen conflict")
    u, v = V.TnT()
    a = n.BilinearForm(
        n.InnerProduct(stress(u, True), gradient(v)) * n.dx(bonus_intorder=2),
        symmetric=True,
    )
    f = n.LinearForm(-v[2] * n.ds("end", bonus_intorder=2))
    a.Assemble()
    f.Assemble()
    print("assembled", flush=True)
    travel = json.loads((RESULTS / "dirichlet-crossing/platen-fem.json").read_text())[
        "d"
    ]
    g = n.GridFunction(V)
    unit = n.GridFunction(V)
    for comp in unit.components:
        comp.Set(1.0)
    for name in "PU":
        mask = free if name == "P" else free & ~sel
        g.vec[:] = 0
        z = g.vec.FV().NumPy()
        if name == "U":
            g.components[2].Set(travel, definedon=top)
            z[~sel] = 0.0
        force = f.vec.CreateVector()
        force[:] = 0.0
        if name == "P":
            force.data = f.vec
        rhs = g.vec.CreateVector()
        rhs.data = force - a.mat * g.vec
        _, val = solve(a.mat, rhs, mask)
        z[mask] = val
        res = g.vec.CreateVector()
        res.data = a.mat * g.vec - force
        r = res.FV().NumPy()
        resid = np.linalg.norm(r[mask]) / np.linalg.norm(rhs.FV().NumPy()[mask])
        coeff = unit.vec.FV().NumPy()
        base = ((coeff * r) * clamp).reshape(3, -1).sum(1)
        reaction = coeff[sel] @ r[sel] if name == "U" else 0.0
        load = (coeff * force.FV().NumPy()).reshape(3, -1).sum(1)
        imbalance = np.linalg.norm(base + load + [0, 0, reaction]) / np.linalg.norm(
            base
        )
        energy = n.InnerProduct(g.vec, a.mat * g.vec) / 2
        work = abs(
            (n.InnerProduct(g.vec, force) + reaction * travel) / (2 * energy) - 1
        )
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        trace_error = (
            np.sqrt(
                n.Integrate(
                    (g.components[2] - travel) ** 2, mesh, definedon=top, order=6
                )
                / area
            )
            / abs(travel)
            if name == "U"
            else abs(load[2] / area + 1)
        )
        info[name] = dict(
            free=int(mask.sum()),
            residual=resid,
            imbalance=imbalance,
            work=work,
            trace_error=trace_error,
            energy=energy,
            reaction=reaction,
            base=base.tolist(),
            peak_KiB=rss,
        )
        print(name, info[name], flush=True)
        if not max(resid, imbalance, work, trace_error) < 1.0e-8 or rss > 15 * 1024**2:
            raise ValueError("control numerical gate")
        tensor = stress(g, True)(mp).reshape(*xyz.shape, 3)
        fields = dict(xyz=xyz, near=tensor)
        if record_field:
            fields["u"] = np.column_stack([c(mp).ravel() for c in g.components])
            path = root / (tag + name + "-vector.npy")
            np.save(path, z)
            info[name]["vector_sha256"] = sha256(path.read_bytes()).hexdigest()
        np.savez_compressed(root / (tag + name + ".npz"), **fields)
        (root / (tag + ".json")).write_text(
            json.dumps(info, indent=2, allow_nan=False) + "\n"
        )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    root = Path(sys.argv[1])
    tag = sys.argv[2]
    h = {"F0": 0.36, "F1": 0.23, "G0": 0.36, "G1": 0.23}[tag]
    if len(sys.argv) > 3:
        rebuild(Path(sys.argv[3]), root / (tag + ".msh"), h, tag.startswith("G"))
    else:
        n.SetNumThreads(4)
        with n.TaskManager():
            system(root, tag)
