"""Direct cubic geometry and field: a crease at the bevel only on affected rows."""

import numpy as np
from scipy.interpolate import BSpline
from scipy import sparse
from turn_sector import Turn, inverse
from history import require


def basis(breaks):
    n = len(breaks) + 4
    return BSpline(np.r_[[0.0] * 4, breaks, [1.0] * 4], np.eye(n), 3, extrapolate=False)


def greville(s):
    return np.convolve(s.t[1:-1], np.ones(3), mode="valid") / 3


def interior(n):
    return np.arange(1, n) / n


def angle(j, q):
    return (2 - j - q) / 2


def section(turn, u, r, pitch):
    # Reverse the section to give positive volume orientation in (X,depth,Z).
    q = 2 * (1 - greville(u))
    lower = q < 1
    split = np.count_nonzero(~lower)
    rows = [turn.rows(1, q[:split] - 1), turn.rows(0, q[split:])]
    C, N, B, V = [np.vstack(x) for x in zip(*rows)]
    ru = greville(r)
    bern = BSpline([0] * 4 + [1] * 4, np.eye(4), 3)(ru)
    dist = np.linalg.norm(C - B, axis=1)
    width = np.minimum(dist / 3, pitch)
    require(width.min() > turn.d.bevel, "no room for bevel")
    poles = np.stack([C, C + width[:, None] * N, B - width[:, None] * V, B], axis=1)
    xz = np.einsum("rj,ujk->urk", bern, poles)
    # One common angular interpolation, also used for the wall normal.
    U = np.linalg.inv(u(greville(u)))
    R = np.linalg.inv(r(ru))
    net = np.einsum("ia,jb,abk->ijk", U, R, xz, optimize=True)
    # The free transition meets both stock planes tangentially. Unconstrained
    # interpolation of an ellipse can otherwise overshoot the stock at the ends.
    net[:2, -1, 1] = turn.top
    net[-2:, -1, 1] = turn.bottom
    return net, U @ N


def angular(turn, u, r):
    # The first radial function preserves the original two tangent directions.
    # All other rows use one common change of angular speed across the joint.
    speed = [
        (b - a) * np.linalg.norm(c(t, 1))
        for (c, a, b), t in zip(turn.sides, (1.0, 0.0))
    ]
    t = speed[1] / sum(speed)
    i = np.argmin(abs(greville(u) - 0.5))
    m = len(r.c)
    skip = np.arange(i * m + 1, (i + 1) * m)
    E = sparse.eye(len(u.c) * m, format="lil")
    for k in skip:
        E[k, k] = 0
        E[k, k - m] = 1 - t
        E[k, k + m] = t
    keep = np.setdiff1d(np.arange(E.shape[0]), skip)
    return E.tocsr()[:, keep], keep


def terminate(turn, xz, u, r, E, keep):
    # Compute the actual depth AFTER relaxing the internal angular rows.
    U = u(greville(u))
    R = r(greville(r))
    x = U @ xz[:, :, 0] @ R.T
    y = np.linalg.solve(U, inverse(turn.hit, x)) @ np.linalg.inv(R.T)
    return (E @ y.ravel()[keep]).reshape(y.shape)


class Space:
    def __init__(self, d, pitch, nu=16, nr=8, nw=3):
        require(
            nu >= 2 and nr >= 2 and nw >= 1 and pitch > d.bevel,
            "invalid resolution or pitch",
        )
        turn = self.turn = Turn(d)
        self.u = basis(sorted([*interior(2 * nu), 0.5, 0.5]))
        self.r = basis(interior(nr))
        xz, n = section(turn, self.u, self.r, pitch)
        E, keep = angular(turn, self.u, self.r)
        xz = (E @ xz.reshape(-1, 2)[keep]).reshape(xz.shape)
        y = terminate(turn, xz, self.u, self.r, E, keep)
        depth = d.bevel
        ref = y.min()
        require(depth < ref and y.max() < d.depth, "invalid terminating face")
        cut = self.cut = depth / ref
        w = basis(np.r_[cut, cut, cut + (1 - cut) * interior(nw)])
        lift = w.insert_knot(cut)
        self.w = BSpline(lift.t, np.eye(len(lift.c)), 3, extrapolate=False)
        # Y is linear through the lip then a quadratic correction reaches the bore.
        z = greville(w)
        corr = np.linalg.solve(w(z), (np.maximum(z - cut, 0) / (1 - cut)) ** 2)
        shape = (*y.shape, len(lift.c))
        self.ids = np.arange(np.prod(shape)).reshape(shape)
        xyz = np.empty((*shape, 3))
        xyz[:, :, :, [0, 2]] = xz[:, :, None, :]
        xyz[:, :, :, 1] = ref * greville(self.w) + (y - ref)[:, :, None] * (
            lift.c @ corr
        )
        # Taper the displacement into the strip. Interior rows with zero taper
        # retain a C1 depth knot even across the end of the bevel.
        taper = np.clip(1 - 4 * greville(self.r), 0, 1)
        self.crease_end = self.r.t[np.flatnonzero(taper)[-1] + 4]
        bevel = depth * np.maximum(1 - greville(self.w) / cut, 0)
        xyz[:, :, :, [0, 2]] += np.einsum("ic,j,k->ijkc", n, taper, bevel)
        blocks = []
        controls = []
        for i, j in zip(*np.unravel_index(keep, y.shape)):
            mat = lift.c if taper[j] == 0 else np.eye(len(lift.c))
            blocks.append(sparse.csr_matrix(mat))
            controls.extend(np.linalg.lstsq(mat, xyz[i, j], rcond=None)[0])
        self.P = sparse.kron(
            E, sparse.eye(len(lift.c)), format="csr"
        ) @ sparse.block_diag(blocks, format="csr")
        self.P.eliminate_zeros()
        self.ctrl = d.world(np.array(controls))
        self.xyz = (self.P @ self.ctrl).reshape(*shape, 3)
        self.axes = self.u, self.r, self.w
        require(
            np.max(abs(self.P.sum(axis=1).A.ravel() - 1)) < 1e-12
            and self.P.data.min() > 0,
            "bad extraction",
        )

        self.screen()

    def screen(self):
        d = self.turn.d
        q = (self.ctrl - d.origin) @ d.axes.T
        lo, hi = self.turn.bounds
        require(np.all((q[:, 0] > lo) & (q[:, 0] < hi)), "crossed projection event")
        margin = 1e-11 * np.ptp(d.box[2])
        require(
            np.all(
                (q[:, 2] >= self.turn.bottom - margin)
                & (q[:, 2] <= self.turn.top + margin)
            ),
            "stock height",
        )
        # A diagnostic, not a closed-span determinant proof.
        samples = []
        for s in self.axes:
            h = np.unique(s.t)
            samples.append(np.sort(np.r_[h, (h[1:] + h[:-1]) / 2]))
        J = np.stack([grid(self, samples, deriv=i) for i in range(3)], axis=-1)
        require(np.all(np.linalg.det(J) > 0), "invalid sampled orientation")

    def eval(self, t, deriv=(0, 0, 0)):
        return np.einsum(
            "ai,aj,ak,ijkd->ad",
            *(s(z, d) for s, z, d in zip(self.axes, t.T, deriv)),
            self.xyz,
            optimize=True,
        )


def grid(space, points, net=None, deriv=-1):
    mats = [s(x, int(k == deriv)) for k, (s, x) in enumerate(zip(space.axes, points))]
    return np.einsum(
        "ui,vj,wk,ijkd->uvwd", *mats, space.xyz if net is None else net, optimize=True
    )
