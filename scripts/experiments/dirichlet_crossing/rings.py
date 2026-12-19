"""Quarter-annulus plane strain: immersed vector Q2 and optional radial collars."""

import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import eigvalsh, solve
from material_intervals import quad


def product(x, y):
    return (x[:, :, None] * y[:, None, :]).reshape(len(x), -1)


class Ring:
    def __init__(self, c, ratio, imposed):
        self.a, self.c, self.b = 10.0, c, 20.0
        self.nu = 0.3
        self.E = 2000.0
        self.ratio = ratio if imposed else 1.0
        self.imposed = imposed
        self.grid = np.linspace(0, self.b, 11)
        self.s = BSpline(np.r_[0, 0, self.grid, self.b, self.b], np.eye(12), 2)
        # Discard only those tensor supports with zero area in the solid.
        low = self.s.t[:-3]
        high = self.s.t[3:]
        ok = (np.hypot.outer(low, low) < self.b) & (np.hypot.outer(high, high) > self.a)
        self.pick = [np.flatnonzero(ok & (i != 0)) for i in np.indices(ok.shape)]
        self.n = sum(map(len, self.pick))
        end = (c + self.b) / 2
        t = np.r_[
            [self.a] * 4, (self.a + c) / 2, [c] * (3 if imposed else 1), [end] * 4
        ]
        # Two final zero coefficients for zero jet extension at the sleeve end.
        self.rad = BSpline(t, np.eye(len(t) - 4)[:, :-2], 3)
        self.m = self.n + self.rad.c.shape[1]
        self.travel = 0.01

    def integration(self, q):
        # Split whenever the radial ordering of a circle or grid line changes.
        radii = np.unique(np.r_[self.rad.t, self.b])
        v = self.grid[1:]
        pts = np.arctan2(v[:, None], v).ravel()
        for r in radii:
            h = v[v < r] / r
            pts = np.r_[pts, np.arccos(h), np.arcsin(h)]
        pts = np.unique(np.r_[0, pts, np.pi / 2])
        pts = pts[np.r_[True, np.diff(pts) > 1e-13]]
        angle, w = quad(pts, q)
        z, dz = quad([0.0, 1.0], q)
        stops = np.sort(
            np.column_stack(
                [
                    np.tile(radii, (len(angle), 1)),
                    v / np.cos(angle[:, None]),
                    v / np.sin(angle[:, None]),
                ]
            ),
            axis=1,
        )
        i, j = np.where(
            (stops[:, :-1] >= self.a) & (stops[:, 1:] <= self.b) & (np.diff(stops) > 0)
        )
        length = (stops[i, j + 1] - stops[i, j])[:, None]
        r = stops[i, j, None] + length * z
        return (
            angle,
            w,
            r.ravel(),
            np.repeat(angle[i], q),
            (w[i, None] * dz * r * length).ravel(),
        )

    def shape(self, r, t):
        c, s = np.cos(t)[:, None], np.sin(t)[:, None]
        x, y = r * c[:, 0], r * s[:, 0]
        p = self.s(x)
        v = self.s(y)
        ix, iy = self.pick
        N = product(p, v)
        dx = product(self.s(x, 1), v)
        dy = product(p, self.s(y, 1))
        # Physical radial/tangential displacement, polar engineering strain.
        rr, tt, rt = [np.zeros((len(t), self.m)) for _ in range(3)]
        dr = c * dx + s * dy
        dt = -s * dx + c * dy
        rr[:, : self.n] = np.c_[c * dr[:, ix], s * dr[:, iy]]
        tt[:, : self.n] = np.c_[-s * dt[:, ix], c * dt[:, iy]]
        rt[:, : self.n] = np.c_[
            c * dt[:, ix] - s * dr[:, ix], s * dt[:, iy] + c * dr[:, iy]
        ]
        radial = np.where((r < self.rad.t[-1])[:, None], self.rad(r), 0.0)
        rr[:, self.n :] = np.where((r < self.rad.t[-1])[:, None], self.rad(r, 1), 0.0)
        tt[:, self.n :] = radial / r[:, None]
        u = np.c_[c * N[:, ix], s * N[:, iy], radial]
        v = np.c_[-s * N[:, ix], c * N[:, iy], np.zeros_like(radial)]
        return u, v, rr, tt, rt

    def stresses(self, r, rr, tt, rt):
        mu = self.E * np.where(r < self.c, 1.0, self.ratio) / (2 * (1 + self.nu))
        mu = mu.reshape((len(r),) + (1,) * (rr.ndim - 1))
        p = mu * 2 * self.nu / (1 - 2 * self.nu) * (rr + tt)
        return 2 * mu * rr + p, 2 * mu * tt + p, mu * rt

    def forms(self, q):
        angle, w, r, t, weights = self.integration(q)
        np.testing.assert_allclose(
            weights.sum(), np.pi * (self.b**2 - self.a**2) / 4, rtol=1e-12
        )
        K = np.zeros((self.m, self.m))
        for idx in np.array_split(np.arange(len(r)), 1 + len(r) // 768):
            eps = self.shape(r[idx], t[idx])[2:]
            for B, S in zip(eps, self.stresses(r[idx], *eps)):
                K += B.T @ (weights[idx, None] * S)
        r = np.full_like(angle, self.a)
        U, _, *eps = self.shape(r, angle)
        T = -self.stresses(r, *eps)[0]
        return (K + K.T) / 2, U, T, w * self.a

    def solve(self, forms, hybrid):
        K, U, T, w = forms
        n = self.m if hybrid else self.n
        K, U, T = K[:n, :n], U[:, :n], T[:, :n]
        A = K.copy()
        beta = 0.0
        if self.imposed:
            C = T.T @ (w[:, None] * T)
            beta = 2 * eigvalsh(C, K, subset_by_index=[n - 1, n - 1])[0]
            flux = U.T @ (w[:, None] * T)
            A += beta * (U.T @ (w[:, None] * U)) - flux - flux.T
            f = self.travel * ((beta * U - T).T @ w)
        else:
            f = U.T @ w
        scale = 1 / np.sqrt(A.diagonal())
        u = scale * solve(
            A * scale[:, None] * scale[None, :], scale * f, assume_a="pos"
        )
        return np.pad(u, (0, self.m - n)), dict(
            n=n,
            beta=beta,
            energy=0.5 * u @ K @ u,
            residual=np.linalg.norm(A @ u - f) / np.linalg.norm(f),
            bore=np.average(U @ u, weights=w),
            pressure=np.average(T @ u, weights=w),
            added_rhs_norm=np.linalg.norm(f[self.n :]),
        )
