"""Patch oracles use closed-form stresses, not prescribed displacements."""

import unittest
from itertools import product

import numpy as np

from elastic import quadrature
from turn_elastic import Cavity, real


class Loads:
    def __init__(self, mesh, alpha, E, nu):
        self.o = mesh.origin
        self.B = mesh.inverse
        self.n = self.B @ np.array([1, -real(alpha), 0])
        self.n /= np.linalg.norm(self.n)
        self.T = (
            E / (1 + nu) * (np.outer(self.n, self.n) + nu / (1 - 2 * nu) * np.eye(3))
        )

    def body(self, X):
        f = np.zeros((len(X), 3, 3), X.dtype)
        f[(X - self.o) @ self.n > 0, :, 2] = -2 * self.T @ self.n
        return f

    def stress(self, X):
        coords = (X - self.o) @ self.B
        v = np.outer(self.n, self.n)
        return np.stack(
            (
                np.broadcast_to(v, (len(X), 3, 3)),
                (coords[:, 2, None, None] - 0.5) * v,
                2 * np.maximum((X - self.o) @ self.n, 0)[:, None, None] * self.T,
            ),
            axis=-1,
        )

    def traction(self, X, n):
        return np.einsum("pijr,pj->pir", self.stress(X), n)


class Transmitted(Loads):
    # u = d * prod(q_j(s_j)^2), d = unit extrusion. Differentiate the
    # separated factors directly, not the numerical basis implementation.
    def __init__(self, mesh, t, a, E, nu):
        super().__init__(mesh, a, E, nu)
        self.left = real(t.curve[0][0])
        self.d = self.B[:, 2] / np.linalg.norm(self.B[:, 2])
        self.mu = E / (2 * (1 + nu))
        self.lam = 2 * self.mu * nu / (1 - 2 * nu)

    def derivatives(self, X):
        u, v, w = ((X - self.o) @ self.B).T
        q = np.array([(u - self.left) * (1 - u), v * (1 - v), w])
        r = np.array([1 + self.left - 2 * u, 1 - 2 * v, np.ones_like(w)])
        f = q * q
        df = 2 * q * r
        ddf = 2 * r * r
        ddf[:2] -= 4 * q[:2]
        grad = np.empty_like(q)
        hess = np.empty((len(X), 3, 3), X.dtype)
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            grad[i] = df[i] * f[j] * f[k]
            hess[:, i, i] = ddf[i] * f[j] * f[k]
            hess[:, i, j] = hess[:, j, i] = df[i] * df[j] * f[k]
        return grad.T @ self.B.T, self.B @ hess @ self.B.T

    def stress(self, X):
        grad, _ = self.derivatives(X)
        g = self.d[None, :, None] * grad[:, None, :]
        sigma = self.mu * (g + g.swapaxes(1, 2)) + self.lam * (grad @ self.d)[
            :, None, None
        ] * np.eye(3)
        return np.concatenate(
            [super().stress(X)[:, :, :, :2], sigma[:, :, :, None]], axis=-1
        )

    def body(self, X):
        _, H = self.derivatives(X)
        q = np.zeros((len(X), 3, 3), X.dtype)
        q[:, :, 2] = -self.mu * np.trace(H, axis1=1, axis2=2)[:, None] * self.d - (
            self.lam + self.mu
        ) * (H @ self.d)
        return q


def patch(t, a, n, E, nu, mode):
    mesh = Cavity(t, a, mode)
    loads = Loads(mesh, a, E, nu)
    if mode == "compact":
        loads = Transmitted(mesh, t, a, E, nu)
    count = 2 if mode == "bridge" else 3
    solution = mesh.solve(
        n,
        E,
        nu,
        lambda X: loads.body(X)[:, :, :count],
        lambda X, N: loads.traction(X, N)[:, :, :count],
        residual_limit=1e-8,
    )

    def read(cell, points):
        X, u, g = solution.sample(cell, points)
        strain = (g + g.swapaxes(1, 2)) / 2
        stress = (
            E
            / (1 + nu)
            * (
                strain
                + np.eye(3)[None, :, :, None]
                * np.einsum("piir->pr", strain)[:, None, None, :]
                * nu
                / (1 - 2 * nu)
            )
        )
        exact = loads.stress(X)[:, :, :, :count]
        scale = np.maximum(1, abs(exact).max(axis=(0, 1, 2)))
        if not ((abs(stress - exact).max(axis=(0, 1, 2)) / scale) < 1e-8).all():
            raise AssertionError(abs(stress - exact).max(axis=(0, 1, 2)) / scale)
        return X, u, stress

    for c in mesh.frames:
        read(c, quadrature(mesh, c, 4)[0])
    yz = np.array(list(product(np.linspace(0, 1, 7), repeat=2)))
    traces = [read(cell, np.insert(yz, 0, 1 - cell[0], axis=1)) for cell in mesh.frames]
    if mode == "compact" and abs(traces[0][2][:, :, :, 2]).max() == 0:
        raise AssertionError("inactive trace")
    for lhs, rhs in zip(*traces):
        np.testing.assert_allclose(lhs, rhs, atol=1e-8, rtol=1e-8)
    return solution


def generated(rng):
    # Control coordinates in a rational frame, distinct gauges on both sides.
    from math import lcm

    from chart import QQ

    w, h, d = [rng.randrange(4, 10) for _ in range(3)]
    a = rng.randrange(1, 4)
    b = rng.randrange(1, 3)
    net = [
        [-a, -2 * QQ(a, 3), -QQ(1, rng.randint(4000, 8000)), 0],
        [b, QQ(3 * b, 4), QQ(b, 2), 0],
    ]
    parents = []
    faces = []
    for side in range(2):
        pts = []
        for i, j, k in product(range(4), range(2), range(2)):
            u, v = (net[0][i], net[1][i]) if not side else (QQ(i * w, 3), 0)
            pts.append((u, h if j else v, k * d))
        factor = rng.randrange(1, 10) * lcm(*(v.denominator for p in pts for v in p))
        parents.append(
            dict(
                id=side,
                degrees=[3, 1, 1],
                shape=[4, 2, 2],
                controls=[[*[int(v * factor) for v in p], factor] for p in pts],
                knots=[[[0, 1]] * (k + 1) + [[1, 1]] * (k + 1) for k in (3, 1, 1)],
            )
        )
        faces.append(
            dict(parent=side, axis=0, upper=not side, domain=[[[0, 1], [1, 1]]] * 2)
        )
    if rng.randrange(2):
        faces.reverse()
    return dict(
        parents=parents,
        interfaces=[
            dict(
                first=faces[0],
                second=faces[1],
                orientation=dict(swap=False, flip_first=False, flip_second=False),
            )
        ],
        embedded_edges=[],
    )


def moved(body):
    from copy import deepcopy

    moved = deepcopy(body)
    for p in moved["parents"]:
        p["controls"] = [
            [2 * z + 3 * w, 2 * x - 5 * w, 2 * y + 7 * w, w]
            for x, y, z, w in p["controls"]
        ]
    return moved


def check(t, a):
    import sympy as sp
    from sympy import Matrix, integrate

    from chart import x, y

    old, new = t.maps(), t.maps(a)
    # Direct restrictions and independent symbolic volume integration.
    for m in (old, new):
        assert [f.compose(x, 1) for f in m[0]] == [f.compose(x, 0) for f in m[1]]
    for i in range(2):
        for q, u in [(y, 0), (x, i)]:
            assert [v.compose(q, u) for v in new[i]] == [
                v.compose(q, u) for v in old[i]
            ]

    def volume(m):
        J = Matrix([p.as_expr() for p in m]).jacobian(sp.symbols("x y z"))
        return integrate(J.det(), *((p, 0, 1) for p in sp.symbols("x y z")))

    assert sum(map(volume, new)) == sum(map(volume, old))
    assert t.certificate(a) < t.certificate(None)


def instance(seed):
    from random import Random

    from turn import candidates, space

    body = generated(Random(seed))
    ((_, _, t, a),) = candidates(body, 8)
    check(t, a)
    ((_, _, r, b),) = candidates(moved(body), 8)
    assert a == b and t.curve == r.curve and t.certificate(a) == r.certificate(b)
    for mode in ("free", "compact", "bridge"):
        space(t, a, mode)
    s = patch(t, a, 10, 7, 0.3, "free")
    p = patch(r, b, 10, 7, 0.3, "free")
    # First two stresses scale identically; unit curvature scales as length.
    np.testing.assert_allclose(p.work, s.work * [8, 8, 32], rtol=1e-8, atol=0)


class Turns(unittest.TestCase):
    def test_seeded(self):
        from multiprocessing import get_context

        with get_context("spawn").Pool(4) as pool:
            pool.map(instance, range(2791, 2841), chunksize=1)

    def test_bad(self):
        from copy import deepcopy
        from random import Random

        from turn import candidates

        for k in range(6):
            b = generated(Random(7))
            p = b["parents"][0]["controls"]
            link = b["interfaces"][0]
            if k == 0:
                p[0][0] += 1
            if k == 1:
                p[0][3] = 0
            if k == 2:
                link["orientation"]["swap"] = True
            if k == 3:
                link["first"]["domain"][0][1] = [1, 2]
            if k == 4:
                p[12][0] = p[8][0]
            if k == 5:
                b["interfaces"] = []
            snapshot = deepcopy(b)
            self.assertFalse(candidates(b, 8))
            self.assertEqual(snapshot, b)


if __name__ == "__main__":
    unittest.main()
