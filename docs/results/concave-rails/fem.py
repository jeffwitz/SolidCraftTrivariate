"""Independent plane strain and meridional T6 reference."""

import numpy as np, gmsh as gm, scipy.sparse as sp, json, sys
from scipy.sparse.linalg import spsolve
from pathlib import Path
from scipy.spatial import cKDTree

E = 210000.0
nu = 0.3
mu = E / 2 / (1 + nu)
lam = E * nu / (1 + nu) / (1 - 2 * nu)


def grid(h, pocket):
    gm.initialize(interruptible=False)
    gm.option.setNumber("General.Terminal", 0)
    gm.option.setNumber("General.NumThreads", 1)
    m = gm.model
    o = m.occ
    pts = [(5, 0), (16, 0), (16, 5), (12, 5), (10, 7), (10, 11), (5, 11)]
    if pocket:
        pts = [(0, 0), (15, 0), (15, 11), (10, 11), (10, 7), (8, 5), (0, 5)]
    arc = 4 if pocket else 3
    p = [o.addPoint(x, z, 0) for x, z in pts]
    center = o.addPoint(8 if pocket else 12, 7, 0)
    c = [
        o.addLine(a, b) if j != arc else o.addCircleArc(a, center, b)
        for j, (a, b) in enumerate(zip(p, p[1:] + p[:1]))
    ]
    o.addPlaneSurface([o.addCurveLoop(c)])
    o.synchronize()
    f = m.mesh.field
    d = f.add("Distance")
    f.setNumbers(d, "CurvesList", [c[arc]])
    f.setNumber(d, "Sampling", 600)
    t = f.add("Threshold")
    for k, v in dict(
        InField=d, SizeMin=h, SizeMax=5 * h, DistMin=0.4, DistMax=3
    ).items():
        f.setNumber(t, k, v)
    f.setAsBackgroundMesh(t)
    for k in (
        "Mesh.MeshSizeExtendFromBoundary",
        "Mesh.MeshSizeFromPoints",
        "Mesh.MeshSizeFromCurvature",
    ):
        gm.option.setNumber(k, 0)
    m.mesh.generate(2)
    m.mesh.setOrder(2)
    tags, xyz, _ = m.mesh.getNodes()
    lookup = np.zeros(int(tags.max()) + 1, int)
    lookup[tags.astype(int)] = np.arange(len(tags))
    X = xyz.reshape(-1, 3)[:, :2]
    T = lookup[m.mesh.getElementsByType(9)[1].astype(int)].reshape(-1, 6)
    top = lookup[
        m.mesh.getElementsByType(8, c[2 if pocket else 5])[1].astype(int)
    ].reshape(-1, 3)
    use = np.unique(T)
    ids = np.full(len(X), -1)
    ids[use] = np.arange(len(use))
    gp, w = m.mesh.getIntegrationPoints(9, "Gauss6")
    gm.finalize()
    return X[use], ids[T], ids[top], np.array(gp).reshape(-1, 3)[:, :2], w


def shape(p):
    r, s = p.T
    L = np.stack([1 - r - s, r, s], 1)
    d = np.array([[-1, -1], [1, 0], [0, 1.0]])
    N = [L[:, i] * (2 * L[:, i] - 1) for i in range(3)]
    D = [(4 * L[:, i, None] - 1) * d[i] for i in range(3)]
    for a, b in [(0, 1), (1, 2), (2, 0)]:
        N.append(4 * L[:, a] * L[:, b])
        D.append(4 * (L[:, a, None] * d[b] + L[:, b, None] * d[a]))
    return np.stack(N, 1), np.stack(D, 1)


def solve(h, case):
    pocket = case == "pocket"
    X, T, top, pts, weights = grid(h, pocket)
    n = len(X)
    m = len(T)
    D0 = np.eye(4) * 2 * mu
    D0[:3, :3] += lam
    D0[3, 3] = mu
    A = np.zeros((m, 12, 12))
    vol = 0
    N, G = shape(pts)
    for w, v, g in zip(weights, N, G):
        j = X[T].transpose(0, 2, 1) @ g
        det = np.linalg.det(j)
        assert det.min() > 0
        grad = g @ np.linalg.inv(j)
        rad = X[T, 0] @ v
        W = (2 * np.pi * rad if pocket else 10) * det * w
        vol += W.sum()
        B = np.zeros((m, 4, 12))
        B[:, 0, :6] = grad[:, :, 0]
        B[:, 1, 6:] = grad[:, :, 1]
        if pocket:
            B[:, 2, :6] = v / rad[:, None]
        B[:, 3, :6] = grad[:, :, 1]
        B[:, 3, 6:] = grad[:, :, 0]
        A += W[:, None, None] * (B.transpose(0, 2, 1) @ D0 @ B)
    ids = np.column_stack([T, T + n])
    K = sp.coo_matrix(
        (A.ravel(), (ids.repeat(12, 1).ravel(), np.tile(ids, (1, 12)).ravel())),
        shape=(2 * n, 2 * n),
    ).tocsr()
    rhs = np.zeros(2 * n)
    for i, j, k in top:
        rhs[n + np.array([i, j, k])] -= (
            (2 * np.pi * X[[i, j, k], 0] if pocket else 10)
            * abs(X[i, 0] - X[j, 0])
            * np.array([1.0, 1.0, 4.0])
            / 6
        )
    free = np.where(np.tile(X[:, 1], 2) > 1e-8)[0]
    if pocket:
        free = free[(free >= n) | (X[free % n, 0] > 1e-8)]
    y = np.zeros_like(rhs)
    y[free] = spsolve(K[free][:, free], rhs[free])
    e = rhs @ y / 2
    assert abs(rhs.sum() + (125 * np.pi if pocket else 50)) < 1e-8
    out = dict(
        h=h,
        unknowns=len(free),
        force=rhs.sum(),
        volume=vol,
        energy=e,
        residual=np.linalg.norm((K @ y - rhs)[free]) / np.linalg.norm(rhs),
    )
    prefix = case + "-fem-" + str(h)
    np.savez_compressed(prefix + ".npz", X=X, T=T, U=y.reshape(2, -1).T)
    Path(prefix + ".json").write_text(json.dumps(out, indent=2))
    print(out, flush=True)


class Reference:
    def __init__(self, h, case):
        self.pocket = case in ("pocket", "boss")
        m = np.load(case + "-fem-" + str(h) + ".npz")
        self.X = m["X"]
        self.T = m["T"]
        self.U = m["U"]
        self.tree = cKDTree(self.X[self.T[:, :3]].mean(1))

    def __call__(self, P, derivatives=False):
        idx = self.tree.query(P, k=12)[1]
        p = P.repeat(12, 0)
        cells = self.T[idx.ravel()]
        x = self.X[cells]
        u = self.U[cells]
        a = np.zeros((len(p), 2)) + 0.33333333333333
        for i in range(6):
            N, D = shape(a)
            J = x.transpose(0, 2, 1) @ D
            a += np.linalg.solve(J, (p - np.einsum("qn,qnd->qd", N, x))[..., None])[
                ..., 0
            ]
        misfit = np.maximum(-a.min(1), a.sum(1) - 1).reshape(len(P), 12)
        use = np.arange(len(P)) * 12 + misfit.argmin(1)
        assert misfit.min(1).max() < 2e-6, misfit.min(1).max()
        N, D = shape(a[use])
        assert np.max(abs(np.einsum("qn,qnd->qd", N, x[use]) - P)) < 1e-8
        U = np.einsum("qn,qnd->qd", N, u[use])
        g = u[use].transpose(0, 2, 1) @ D @ np.linalg.inv(x[use].transpose(0, 2, 1) @ D)
        if derivatives:
            return U, g
        e = np.column_stack(
            [
                g[:, 0, 0],
                g[:, 1, 1],
                U[:, 0] / P[:, 0] if self.pocket else np.zeros(len(P)),
            ]
        )
        return U, np.column_stack(
            [2 * mu * e + lam * e.sum(1)[:, None], mu * (g[:, 0, 1] + g[:, 1, 0])]
        )


if __name__ == "__main__":
    for h in sys.argv[2:]:
        solve(float(h), sys.argv[1])
