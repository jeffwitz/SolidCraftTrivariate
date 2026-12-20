"""Floating-point mechanics of a field lifted on the unchanged J3-R maps."""

from functools import lru_cache
from itertools import product
import numpy as np
from scipy.interpolate import BSpline
from space import line, kron, refine

YOUNG = 70000.0
POISSON = 0.33
MU = YOUNG / (2 * (1 + POISSON))
LAM = 2 * MU * POISSON / (1 - 2 * POISSON)


@lru_cache(None)
def bern(p):
    return BSpline(np.repeat([0.0, 1.0], p + 1), np.eye(p + 1), p)


def tensor(lines, x):
    rows = [(b(t), b(t, nu=1)) for b, t in zip(lines, x.T)]
    return np.stack(
        [
            np.einsum(
                "pi,pj,pk->pijk", *(r[i == j] for j, r in enumerate(rows))
            ).reshape(len(x), -1)
            for i in (-1, 0, 1, 2)
        ]
    )


def array(p, x):
    return tensor([bern(i) for i in p], x)


def physical(net, m):
    h = m @ net.reshape(-1, 4)
    w = h[0, :, 3:]
    x = h[0, :, :3] / w
    j = (h[1:, :, :3] - x * h[1:, :, 3:]) / w
    return x, j.transpose(1, 2, 0)


def geometry(net, x):
    return physical(net, array(tuple(d - 1 for d in net.shape[:3]), x))


@lru_cache(None)
def moments(p):
    t = np.array([0.0, 0.5, 1.0])
    return kron(*(bern(d)(t) for d in p))


def interpolant(net):
    # Bernstein coefficients of the Q2 interpolant to the actual physical map.
    v = moments(tuple(d - 1 for d in net.shape[:3])) @ net.reshape(-1, 4)
    return np.linalg.solve(moments((2, 2, 2)), v[:, :3] / v[:, 3:])


def affine_control(space):
    # Independent global scatter of the local interpolants at each surviving level.
    a = np.full((space.n, 3), np.nan)
    from space import groups

    for e, (ids, t) in enumerate(space.maps):
        c = interpolant(space.mesh.nets[e])
        coeff = []
        for lev in range(space.levels[e] + 1):
            if lev:
                c = refine(lev - 1) @ c
            coeff.append(c[space.entity[e, groups(lev)[0]] == lev])
        q = np.vstack(coeff)
        assert np.max(abs(t @ q - c)) < 1e-10
        prev = a[ids]
        assert np.all(np.isnan(prev) | (abs(prev - q) < 1e-10))
        a[ids] = q
    assert np.isfinite(a).all()
    return a


def constitutive(g, lame=(LAM, MU)):
    lam, mu = lame
    return mu * (g + g.swapaxes(-1, -2)) + lam * np.trace(g, axis1=-2, axis2=-1)[
        ..., None, None
    ] * np.eye(3)


@lru_cache(None)
def gauss(q):
    a, b = np.polynomial.legendre.leggauss(q)
    return (a + 1) * 0.5, b * 0.5


@lru_cache(None)
def nodes(q, dim):
    a, w = gauss(q)
    return np.array(list(product(a, repeat=dim))), np.array(
        list(product(w, repeat=dim))
    ).prod(1)


@lru_cache(120)
def matrices(p, q, n, sub, top=None):
    x, w = nodes(q, 3 if top is None else 2)
    if top is not None:
        x = np.insert(x, top[0], float(top[1]), axis=1)
    r = (x + sub) / n
    return (
        array(p, r),
        array((2, 2, 2), r),
        array((1, 1, 1), r),
        array((2, 2, 2), x),
        w,
    )


def lift(x, j, b, h, c):
    defect = x - b[0] @ c
    dj = j - (b[1:] @ c).transpose(1, 2, 0)
    phi = h[0, :, :, None] * defect[:, None, :]
    grad = (
        h[0, :, :, None, None] * dj[:, None, :, :]
        + defect[:, None, :, None] * h[1:].transpose(1, 2, 0)[:, :, None, :]
    )
    return phi.reshape(len(x), 24), grad.reshape(len(x), 24, 3)


def stencil(mesh, e):
    vs = mesh.corners[e].ravel()
    local = sorted(set(i for v in vs for i in mesh.stencil[v][0]))
    a = np.zeros((24, len(local)))
    for r, v in enumerate(vs):
        keys, g = mesh.stencil[v]
        a[3 * r : 3 * r + 3, np.searchsorted(local, keys)] = g
    return np.array(local, np.int32), a


def transforms(space, e):
    mesh = space.mesh
    net = mesh.nets[e]
    poly = net.shape == (3, 3, 3, 4) and np.all(net[..., 3] == 1)
    if not poly:
        keys, b = stencil(mesh, e)
    for sub, ids, a in space.spans_of(e):
        if poly:
            order = np.argsort(ids)
            yield sub, ids[order], a[:, order]
        else:
            cols = np.union1d(ids, keys)
            t = np.zeros((51, len(cols)))
            t[:27, np.searchsorted(cols, ids)] = a
            t[27:, np.searchsorted(cols, keys)] = b
            yield sub, cols, t


def tabulate(net, c, n, sub, q, t, side=None):
    p = tuple(d - 1 for d in net.shape[:3])
    m, b, h, s, w = matrices(p, q, n, sub, side)
    x, j = physical(net, m)
    if side is None:
        det = np.linalg.det(j)
        if not (det > 0).all():
            raise ValueError("inverted quadrature")
        g = s[1:] * n
        if len(t) > 27:
            g = np.concatenate((g, lift(x, j, b, h, c)[1].transpose(2, 0, 1)), axis=2)
        grad = (g @ t).transpose(1, 2, 0) @ np.linalg.inv(j)
        return grad, w * det / (n**3)
    axis = side[0]
    jac = np.linalg.norm(
        np.cross(j[:, :, (axis + 1) % 3], j[:, :, (axis + 2) % 3]), axis=1
    )
    base = s[0]
    if len(t) > 27:
        base = np.hstack((base, lift(x, j, b, h, c)[0]))
    return base @ t, w * jac / (n * n)


class Field:
    def __init__(self, space, u, lame=(LAM, MU)):
        self.lame = lame
        self.space = space
        self.u = u
        mesh = space.mesh
        self.g = np.array([a @ u[rows] for rows, a in mesh.stencil])
        self.c = [interpolant(net) for net in mesh.nets]
        self.coeff = [a @ u[j] for j, a in space.maps]

    def evaluate(self, e, x):
        mesh = self.space.mesh
        y, j = geometry(mesh.nets[e], x)
        n = 2 ** self.space.levels[e]
        h = array((1, 1, 1), x)
        b = array((2, 2, 2), x)
        m = b if n == 1 else tensor([line(n)] * 3, x)
        v, grad = lift(y, j, b, h, self.c[e])
        g = self.g[mesh.corners[e].ravel()].reshape(24, -1)
        d = m @ self.coeff[e]
        u = d[0] + v @ g
        param = d[1:].transpose(1, 2, 0) + g.T @ grad
        return y, j, u, param @ np.linalg.inv(j)
