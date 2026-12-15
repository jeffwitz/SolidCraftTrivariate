"""Hierarchical H1 enrichment on entities near both sections."""

from scipy.spatial import cKDTree
import ngsolve as n
import numpy as np


def enrich(mesh):
    tree = cKDTree(np.load("probes.npz")["xyz"].reshape(-1, 3))
    distance = tree.query(
        np.asarray([v.point for v in mesh.vertices]), distance_upper_bound=1.500001
    )[0]
    near = distance <= 1.5
    basis = n.H1(mesh, order=2, dirichlet="base", order_policy=n.ORDER_POLICY.VARIABLE)
    count = basis.ndof
    edges = set()
    faces = set()
    cells = []
    for t in mesh.Elements():
        if any(near[v.nr] for v in t.vertices):
            edges.update(e.nr for e in t.edges)
            faces.update(f.nr for f in t.faces)
            cells.append(t.nr)
    for kind, idx in ((n.EDGE, edges), (n.FACE, faces)):
        for i in sorted(idx):
            basis.SetOrder(n.NodeId(kind, i), 3)
    for t in mesh.Elements():
        if any(e.nr in edges for e in t.edges):
            basis.SetOrder(n.NodeId(n.CELL, t.nr), 3)
    basis.UpdateDofTables()
    basis.FinalizeUpdate()
    assert basis.ndof == count + len(edges) + len(faces)
    assert all(basis.GetFE(n.ElementId(n.VOL, k)).ndof == 20 for k in cells)
    print("enriched tets, edges, faces", len(cells), len(edges), len(faces))
    return n.FESpace([basis] * 3)


def gradient(u):
    components = u if isinstance(u, list) else u.components
    return n.CF(tuple(n.grad(c) for c in components), dims=(3, 3))
