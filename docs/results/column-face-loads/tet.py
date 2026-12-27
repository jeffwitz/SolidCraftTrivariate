"""Quadratic tetrahedra on the independently built SolidCraft STEP."""

import numpy as np
import gmsh as gm
import scipy.sparse as sp
from cvxopt import cholmod, matrix, spmatrix

mu = 210000 / 2 / 1.3
lam = 210000 * 0.3 / 1.3 / 0.4


def basis(p):
    # Gmsh's last two edges are 23 and 13.
    bary = np.column_stack((1 - p.sum(1), p))
    g = np.vstack((-np.ones(3), np.eye(3)))
    i, j = np.array([(0, 1), (1, 2), (2, 0), (0, 3), (2, 3), (1, 3)]).T
    return (
        np.column_stack((bary * (2 * bary - 1), 4 * bary[:, i] * bary[:, j])),
        np.concatenate(
            (
                (4 * bary - 1)[..., None] * g,
                4 * (bary[:, i, None] * g[j] + bary[:, j, None] * g[i]),
            ),
            axis=1,
        ),
    )


def generate(step, h, size=None):
    gm.initialize(interruptible=False)
    for k, v in [
        ("General.Terminal", 0),
        ("General.NumThreads", 1),
        ("Mesh.MeshSizeMax", h),
        ("Mesh.MeshSizeMin", h / 8),
        ("Mesh.MeshSizeFromCurvature", 16),
        ("Mesh.ElementOrder", 2),
        ("Mesh.HighOrderOptimize", 1),
    ]:
        gm.option.setNumber(k, v)
    gm.model.occ.importShapes(str(step))
    gm.model.occ.synchronize()
    m = gm.model.mesh
    if size is not None:
        gm.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        m.setSizeCallback(size)
    m.generate(3)
    tags, x, _ = m.getNodes()
    lookup = np.full(int(tags.max()) + 1, -1)
    lookup[tags] = np.arange(len(tags))
    t = lookup[m.getElementsByType(11)[1]].reshape(-1, 10)
    tri = lookup[m.getElementsByType(9)[1]].reshape(-1, 6)
    assert np.array_equal(np.unique(t), np.arange(len(tags)))
    return x.reshape(-1, 3), t, tri, lookup


def system(x, t, tri, zlevel, seat):
    n = len(x)
    q, w = gm.model.mesh.getIntegrationPoints(11, "Gauss5")
    _, D = basis(q.reshape(-1, 3))
    V = 0.0
    K = sp.csr_matrix((3 * n, 3 * n))
    for start in range(0, len(t), 2500):
        c = t[start : start + 2500]
        A = np.zeros((len(c), 10, 3, 10, 3))
        for g, weight in zip(D, w):
            J = x[c].transpose(0, 2, 1) @ g
            d = np.linalg.det(J)
            assert d.min() > 0
            wt = d * weight
            V += wt.sum()
            B = g @ np.linalg.inv(J)
            C = (
                B.reshape(len(c), 30, 1) * wt[:, None, None] * B.reshape(len(c), 1, 30)
            ).reshape(A.shape)
            A += lam * C + mu * C.transpose(0, 1, 4, 3, 2)
            L = mu * np.trace(C, axis1=2, axis2=4)
            for i in range(3):
                A[:, :, i, :, i] += L
        ids = (3 * c[:, :, None] + np.arange(3)).reshape(len(c), 30)
        K += sp.coo_matrix(
            (A.ravel(), (ids.repeat(30, 1).ravel(), np.tile(ids, (1, 30)).ravel())),
            shape=K.shape,
        ).tocsr()
    top = tri[(abs(x[tri, 2] - zlevel) < 1e-8).all(1)]
    if seat:
        top = top[(np.linalg.norm(x[top, :2] - [10, 10], axis=2) < 5.01).all(1)]
    assert len(top)
    f = np.zeros(x.shape)
    q, w = gm.model.mesh.getIntegrationPoints(9, "Gauss6")
    for (u, v, _), wt in zip(q.reshape(-1, 3), w):
        N, G = basis(np.array([[u, v, 0.0]]))
        ids = [0, 1, 2, 4, 5, 6]
        J = x[top, :2].transpose(0, 2, 1) @ G[0, ids, :2]
        det = np.linalg.det(J)
        assert det.min() > 0
        np.add.at(f[:, 2], top, -det[:, None] * wt * N[0, ids])
    print("load", f.sum(), flush=True)
    fixed = np.broadcast_to(x[:, 2:3] < 1e-8, x.shape).copy()

    free = np.flatnonzero(~fixed.ravel())
    A = sp.tril(K[free][:, free], format="coo")
    rhs = matrix(f.ravel()[free])
    cholmod.linsolve(spmatrix(A.data, A.row, A.col, size=A.shape), rhs)
    u = np.zeros_like(x)
    u.ravel()[free] = np.asarray(rhs).ravel()
    residual = np.linalg.norm((K @ u.ravel() - f.ravel())[free]) / np.linalg.norm(f)
    assert residual < 1e-8
    return u, dict(
        volume=V, free=len(free), residual=residual, energy=(u * f).sum() / 2
    )


def recheck(p, x, t):
    # Gmsh can return a neighbour just outside the requested tetrahedron.
    # Require a positive witness. Failure to find one stays indeterminate.
    from scipy.spatial import cKDTree

    tree = cKDTree(x[t[:, :4]].mean(1))
    candidates = t[tree.query(p, k=48)[1]]
    X = x[candidates]
    r = np.full((*X.shape[:2], 3), 0.25)
    for _ in range(6):
        N, G = basis(r.reshape(-1, 3))
        J = X.swapaxes(-1, -2) @ G.reshape(*X.shape)
        delta = p[:, None, :] - (N.reshape(len(p), 48, 1, 10) @ X)[:, :, 0]
        r += np.linalg.solve(J, delta[..., None])[..., 0]
    N, _ = basis(r.reshape(-1, 3))
    err = abs(p[:, None, :] - (N.reshape(len(p), 48, 1, 10) @ X)[:, :, 0]).max(2)
    excess = np.maximum(-r.min(2), r.sum(2) - 1)
    excess[err >= 1e-9] = np.inf
    idx = np.arange(len(p)), excess.argmin(1)
    return candidates[idx], r[idx], excess[idx]
