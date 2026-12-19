"""Mesh the two STEP phases together. Material ownership by Boolean ancestry."""

import sys
import math
import gmsh as g
import numpy as np
from mesh import repair
from skin import design, WIDTH, extrema, require

m = g.model
occ = m.occ


def cutter(arcs, d, axis, start, length):
    def point(v):
        return occ.addPoint(*d.world(np.insert(v, axis, start)))

    joints = [point(c.c[0]) for c in arcs]
    edges = []
    for i, c in enumerate(arcs):
        ids = [joints[i], *map(point, c.c[1:-1]), joints[(i + 1) % len(arcs)]]
        t, mult = np.unique(c.t, return_counts=True)
        edges.append(occ.addBSpline(ids, degree=c.k, knots=t, multiplicities=mult))
    face = occ.addPlaneSurface([occ.addWire(edges, checkClosed=True)])
    return [v for v in occ.extrude([(2, face)], *(d.axes[axis] * length)) if v[0] == 3]


def split(d, b, s):
    body = occ.importShapes("native.step")
    assert len(body) == 1
    bore = cutter(b, d, 2, -WIDTH, d.box[2, 1] + 2 * WIDTH)
    side = cutter(s, d, 1, -WIDTH, d.depth + 2 * WIDTH)
    union, _ = occ.fuse(bore, side)
    parts, ancestry = occ.fragment(body, union)
    material = set(ancestry[0])
    skin = material.intersection(set(ancestry[1]))
    core = material - skin
    occ.remove([v for v in parts if v[0] == 3 and v not in material], recursive=True)
    occ.synchronize()
    require(skin and core and set(m.getEntities(3)) == material, "volume split")
    for name, p in [("skin", skin), ("core", core)]:
        print(name, p, sum(occ.getMass(*e) for e in p), flush=True)
        m.addPhysicalGroup(3, [k for _, k in p], name=name)
    tags = {"base": [], "end": [], "free": []}
    shared = []
    for _, k in m.getEntities(2):
        up, _ = m.getAdjacencies(2, k)
        if len(up) == 2:
            shared.append(k)
            continue
        if not len(up):
            continue
        z, Z = np.array(m.getBoundingBox(2, k))[[2, 5]]
        tags[
            "base" if Z < 1e-5 else ("end" if z > d.box[2, 1] - 1e-5 else "free")
        ].append(k)
    print(
        "faces",
        len(shared),
        tags["base"],
        tags["end"],
        [sum(occ.getMass(2, k) for k in tags[t]) for t in ["base", "end"]],
        flush=True,
    )
    for name, p in tags.items():
        m.addPhysicalGroup(2, p, name=name)


def main(name, h, remote):
    g.initialize()
    g.option.setNumber("General.Verbosity", 2)
    g.option.setNumber("General.NumThreads", 1)
    for k, v in [
        ("MeshSizeExtendFromBoundary", 0),
        ("MeshSizeFromPoints", 0),
        ("Algorithm3D", 10),
        ("MshFileVersion", 2.2),
    ]:
        g.option.setNumber("Mesh." + k, v)
    d, b, s = design()
    split(d, b, s)
    turns = [d.side[i](t) for x, i, t in extrema(d.side)]
    through = [d.bore[i](t) for x, i, t in extrema(d.bore)]

    def size(dim, tag, x, y, z, lc):
        y -= d.origin[1]
        r = min(math.hypot(x - u, z - v) for u, v in turns)
        p = min(math.hypot(x - u, y - v) for u, v in through)
        return min(
            remote,
            h + 0.39 * max(0, r - 1.6, y - d.depth),
            1.25 * h + 0.32 * max(0, p - 1.6),
            1.35 + 0.47 * max(0, d.box[2, 1] - 3 - z),
            1.35 + 0.55 * max(0, abs(z - 30) - 6),
        )

    m.mesh.setSizeCallback(size)
    m.mesh.generate(3)
    m.mesh.setOrder(2)
    tags, p, _ = m.mesh.getNodes()
    xyz = np.empty((int(max(tags)) + 1, 3))
    xyz[tags] = p.reshape(-1, 3)
    tet = m.mesh.getElementsByType(11)[1].reshape(-1, 10)
    print("mesh", len(tags), len(tet), flush=True)
    repair(xyz, tet)
    for t in np.unique(tet[:, 4:]):
        m.mesh.setNode(int(t), xyz[t], [])
    g.write(name + ".msh")
    g.finalize()


if __name__ == "__main__":
    main(sys.argv[1], *map(float, sys.argv[2:]))
