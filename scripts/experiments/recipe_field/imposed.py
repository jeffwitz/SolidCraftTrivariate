"""Strong constant displacement components on complete planar macro traces.

Only whole, tagged, exterior faces on a common horizontal plane are admitted.
The selection is topological; the geometry check cannot invent another face.
"""

from copy import copy
import numpy as np
from elastic import apply, components
from maps import Field, nodes
from space import face
from sparse_spd import Cholesky


def plane_fit(mesh, v, incident):
    # The in-plane fit must not involve any free vertex outside the patch.
    edges = sorted(incident)
    t = (mesh.x[edges] - mesh.x[v])[:, :2]
    h = np.linalg.norm(t, axis=1)
    if np.any(h == 0) or np.linalg.matrix_rank(t / h[:, None]) != 2:
        raise ValueError("tangential rank")
    tangential = np.linalg.pinv(t / h[:, None]) / h
    off = sorted(j for j in mesh.neighbours[v] if mesh.x[j, 2] != mesh.x[v, 2])
    b = mesh.x[off] - mesh.x[v]
    z = b[:, 2]
    if not z @ z > 0:
        raise ValueError("missing transverse neighbour")
    normal = z / (z @ z)
    fit = np.zeros((3, len(edges) + len(off)))
    fit[:2, : len(edges)] = tangential
    fit[2, : len(edges)] = -normal @ b[:, :2] @ tangential
    fit[2, len(edges) :] = normal
    return [v] + edges + off, np.column_stack((-fit.sum(1), fit))


def adapted(mesh, selected):
    if not selected or len(set(selected)) != len(selected):
        raise ValueError("empty or repeated faces")
    vertices = {}
    height = None
    for e, side in selected:
        if e < 0 or e >= len(mesh.tags) or mesh.tags[e].get(side) != "top":
            raise ValueError("not an exterior top face")
        corners = face(mesh.corners[e], side)
        if height is None:
            height = mesh.x[corners[0, 0], 2]
        net = face(mesh.nets[e], side)
        if not np.all(net[..., 2] == height * net[..., 3]):
            raise ValueError("nonplanar or different elevation")
        for (i, j), v in np.ndenumerate(corners):
            if v in mesh.fixed:
                raise ValueError("clamp conflict")
            vertices.setdefault(v, set()).update([corners[1 - i, j], corners[i, 1 - j]])
    new = copy(mesh)
    new.stencil = mesh.stencil.copy()
    for v, others in vertices.items():
        new.stencil[v] = plane_fit(mesh, v, others)
    return new


def prescribed(s, selected, values):
    """Return a lift and a component mask in the original numbering."""
    if (
        not values
        or not set(values) <= {0, 1, 2}
        or not np.isfinite(list(values.values())).all()
    ):
        raise ValueError("invalid displacement components")
    ids = set()
    for e, side in selected:
        indices, matrix = s.trace(e, side, s.levels[e])
        if not np.all(matrix.sum(-1) == 1):
            raise ArithmeticError("trace lost partition of unity")
        ids.update(indices)
    rows = np.array(sorted(ids), dtype=int)
    if not len(rows) or not np.all(s.free[rows]):
        raise ValueError("missing or conflicting trace")
    u = np.zeros((s.n, 3))
    constrained = np.zeros_like(u, dtype=bool)
    for k, d in values.items():
        u[rows, k] = d
        constrained[rows, k] = True
    return u, constrained


def equilibrate(k, s, f, lift, mask):
    # K is upper block triangular. Project its scalar upper triangle only
    # after lifting the inhomogeneous boundary on the full matrix.
    free = s.free[:, None] & ~mask
    a = components(k, s)
    keep = free[s.free].ravel()
    if not keep.all():
        a = a[keep, :][:, keep]
    rhs = (f - apply(k, lift))[free]
    u = lift.copy()
    solver = Cholesky()
    try:
        solver.factorize(a)
        u[free] = solver.solve(rhs)
    finally:
        solver.close()
    ku = apply(k, u)
    residual = ku - f
    base = residual[~s.free].sum(0)
    reaction = np.where(mask, residual, 0.0).sum(0)
    total = f.sum(0)
    energy = float(np.vdot(u, ku) / 2)
    work = float(np.vdot(f, u) + np.vdot(lift, residual))
    return u, dict(
        free=int(free.sum()),
        imposed=int(mask.sum()),
        energy=energy,
        base=base.tolist(),
        reaction=reaction.tolist(),
        force=total.tolist(),
        imbalance=float(np.linalg.norm(base + reaction + total) / np.linalg.norm(base)),
        residual=float(np.linalg.norm(residual[free]) / np.linalg.norm(rhs)),
        work_error=abs(work / (2 * energy) - 1),
    )


def observe(s, u, selected, d, order):
    """Sample the actual corrected field independently of the elimination mask."""
    field = Field(s, u)
    q, weights = nodes(order, 2)
    sums = np.zeros((2, 4))
    maxima = np.zeros((2, 2))
    for e, tags in enumerate(s.mesh.tags):
        for side, tag in tags.items():
            if tag != "top":
                continue
            axis, end = side
            i = int((e, side) not in selected)
            n = 2 ** int(s.levels[e])
            grid = np.indices((n, n)).reshape(2, -1).T
            x = ((grid[:, None, :] + q) / n).reshape(-1, 2)
            _, j, v, _ = field.evaluate(e, np.insert(x, axis, float(end), axis=1))
            t = np.delete(j, axis, axis=2)
            a = (
                np.linalg.norm(np.cross(t[:, :, 0], t[:, :, 1]), axis=1)
                * np.tile(weights, len(grid))
                / n**2
            )
            z = v[:, 2]
            sums[i] += [a.sum(), a @ z, a @ ((z - d) ** 2), a @ (z**2)]
            maxima[i] = np.maximum(
                maxima[i], [abs(z - d).max(), np.linalg.norm(v[:, :2], axis=1).max()]
            )
    out = {}
    for key, (a, integral, err, z2), (maximum, tangent) in zip(
        ("selected", "outside"), sums, maxima
    ):
        if a:
            out[key] = dict(
                area=float(a),
                mean=float(integral / a),
                rms_about_d=float(np.sqrt(err / a)),
                max_about_d=float(maximum),
                tangent_max=float(tangent),
                stdev=float(np.sqrt(max(0, z2 / a - (integral / a) ** 2))),
            )
    return out
