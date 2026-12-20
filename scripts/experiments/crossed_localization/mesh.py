"""Only mesh the audited native export. No CAD construction or Boolean."""

import sys
import math
from itertools import product
import gmsh as g
import numpy as np


def opening_size(h, remote, x, y, z):
    # Both ends of the side profile, both ends of the through profile,
    # blind edge and a coarser background. Distances in mm.
    tip = min(math.hypot(x - 31.84, z - 30.7), math.hypot(x + 9.49, z - 32.27))
    through = min(math.hypot(x + 13, y + 3), math.hypot(x - 20.5, y - 9))
    floor = math.hypot(y - 15, max(0, abs(z - 30.5) - 5.6, -9.6 - x, x - 32))
    return min(
        remote,
        h + 0.36 * max(0, tip - 1.25, y - 15),
        1.65 * h + 0.45 * through,
        1.5 * h + 0.48 * floor,
        1.3 + 0.55 * max(0, 47 - z),
        2.1 + 0.5 * max(0, abs(z - 30) - 6),
    )


def mesh(name, h, remote):
    g.initialize()
    m = g.model
    g.option.setNumber("General.NumThreads", 1)
    g.option.setNumber("General.Verbosity", 2)
    for k, v in (
        ("MeshSizeExtendFromBoundary", 0),
        ("MeshSizeFromPoints", 0),
        ("Algorithm3D", 10),
        ("MshFileVersion", 2.2),
    ):
        g.option.setNumber("Mesh." + k, v)
    m.occ.importShapes("native.step")
    m.occ.synchronize()
    (solid,) = m.getEntities(3)
    labels = {"base": [], "end": [], "free": []}
    for _, tag in m.getEntities(2):
        *_, z, _, _, top = m.getBoundingBox(2, tag)
        label = "base" if top < 1e-5 else ("end" if z > 50 - 1e-5 else "free")
        labels[label].append(tag)
    print("planes", labels["base"], labels["end"], flush=True)
    for key, tags in labels.items():
        m.addPhysicalGroup(2, tags, name=key)
    m.addPhysicalGroup(3, [solid[1]], name="solid")

    def size(dim, tag, x, y, z, lc):
        return opening_size(h, remote, x, y, z)

    m.mesh.setSizeCallback(size)
    m.mesh.generate(3)
    m.mesh.setOrder(2)
    tags, points, _ = m.mesh.getNodes()
    x = np.empty((int(max(tags)) + 1, 3))
    x[tags] = points.reshape(-1, 3)
    tet = m.mesh.getElementsByType(11)[1].reshape(-1, 10)
    print("mesh", len(tags), len(tet), flush=True)
    repair(x, tet)
    for t in np.unique(tet[:, 4:]):
        m.mesh.setNode(int(t), x[t], [])
    g.write(name + ".msh")
    g.finalize()


def jacobians():
    # det J of a ten-node tetrahedron is cubic. Transform its 20 lattice
    # values to Bernstein coefficients for a numerical orientation screen.
    ijk = np.array([a for a in product(range(4), repeat=4) if sum(a) == 3])
    t = ijk / 3
    c = 6 / np.prod(np.array([1, 1, 2, 6])[ijk], axis=1)
    b = (t[:, None, :] ** ijk).prod(2) * c
    coords = g.model.mesh.getElementProperties(11)[4].reshape(-1, 3)
    bary = np.column_stack((1 - coords.sum(1), coords))
    i, j = np.nonzero(bary[4:] == 0.5)[1].reshape(-1, 2).T
    d = np.vstack((-np.ones(3), np.eye(3)))
    derivatives = np.concatenate(
        (
            (4 * t[:, :, None] - 1) * d,
            4 * (t[:, i, None] * d[j] + t[:, j, None] * d[i]),
        ),
        axis=1,
    )
    return i, j, derivatives, np.linalg.inv(b)


def repair(x, tet):
    i, j, grad, transform = jacobians()
    midpoint = x.copy()
    midpoint[tet[:, 4:]] = (x[tet[:, i]] + x[tet[:, j]]) / 2
    checks = np.arange(len(tet))
    det = np.linalg.det(x[tet[:, 1:4]] - x[tet[:, 0, None]])
    if det.min() <= 0:
        raise ValueError("inverted linear mesh")
    changed = set()
    for _ in range(24):
        ratios = []
        for start in range(0, len(checks), 4096):
            sub = checks[start : start + 4096]
            local = x[tet[sub]]
            jac = np.einsum("qij,eik->eqjk", grad, local - local[:, :1, :])
            ratios.append((np.linalg.det(jac) @ transform.T).min(1) / det[sub])
        ratio = np.concatenate(ratios)
        bad = checks[ratio < 0.12]
        if not len(bad):
            print("curvature repairs", len(changed), "nodes", flush=True)
            return
        ids = np.unique(tet[bad, 4:])
        changed.update(ids)
        x[ids] = (x[ids] + midpoint[ids]) / 2
        checks = np.flatnonzero(np.isin(tet[:, 4:], ids).any(1))
    raise ValueError("positive Jacobian bound not obtained")


if __name__ == "__main__":
    mesh(sys.argv[1], float(sys.argv[2]), float(sys.argv[3]))
