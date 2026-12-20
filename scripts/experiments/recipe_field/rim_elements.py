"""Regular rational round sectors and conforming C0 fields on wedges or stairs.

The Duffy coordinates are for integration only. All derivatives, including on
edges, use the uncollapsed prism chart. Tetrahedra use affine restrictions.
"""

from itertools import product
import numpy as np
from maps import bern, nodes

VERTICES = np.array(
    [(u, v, t) for t in (0.0, 1.0) for u, v in [(0, 0), (1, 0), (0, 1)]]
)
STAIRS = ((0, 1, 2, 5), (0, 1, 4, 5), (0, 3, 4, 5))


def pieces(sec, mode):
    if mode not in ("W", "M", "R"):
        raise ValueError("unknown mixed space")
    return range(3) if mode == "M" and sec.tapered else (None,)


def tet_vertices(k, sign=1):
    v = VERTICES[list(STAIRS[k])]
    if np.linalg.det(v[1:] - v[0]) * sign < 0:
        v[[1, 2]] = v[[2, 1]]
    return v


def rule(k, q, sign):
    if sign not in (-1, 1):
        raise ValueError("zero orientation")
    p, w = nodes(q, 3)
    a, b, c = p.T
    x = np.column_stack(((1 - b) * a, b, c))
    if k is None:
        d = np.eye(3)
        if sign < 0:
            d = d[[1, 0, 2]]
        return x @ d, w * (1 - b), d.T
    v = tet_vertices(k, sign)
    d = (v[1:] - v[0]).T
    x[:, :2] *= (1 - c)[:, None]
    return v[0] + x @ d.T, w * (1 - b) * (1 - c) ** 2, d


def geometry(corners, x):
    u, v, t = x.T
    f = (1 + v) / (1 + v * v)
    r = u * f
    h = v * (1 + r)
    dr = u * (1 - 2 * v - v * v) / (1 + v * v) ** 2
    a = corners[:, 0]
    b = corners[:, 1] - a
    z = corners[:, 2] - a

    def blend(line):
        return line[0] + t[:, None] * (line[1] - line[0])

    y = blend(a) + r[:, None] * blend(b) + h[:, None] * blend(z)
    d = blend(b) + v[:, None] * blend(z)
    j = np.stack(
        (
            f[:, None] * d,
            dr[:, None] * d + (1 + r[:, None]) * blend(z),
            a[1] - a[0] + r[:, None] * (b[1] - b[0]) + h[:, None] * (z[1] - z[0]),
        ),
        axis=-1,
    )
    return y, j


def affine_nodes(corners):
    # Triangular quadratic interpolation at corners and edge midpoints;
    # interpolation along the axis is linear. Used by both fields.
    a, b, c = corners.transpose(1, 0, 2)
    st = (
        2 * geometry(corners, np.array([[0.5, 0.5, 0], [0.5, 0.5, 1]]))[0] - (b + c) / 2
    )
    p = np.stack([a, b, c, (a + b) / 2, (a + c) / 2, st])
    return np.stack((p[:, 0], p.mean(axis=1), p[:, 1]), axis=1).reshape(18, 3)


def uv_extension(x, k):
    """P2 tetrahedral interpolant of u*v*B_j^2(t) using edge midpoints.

    Vertex values vanish. Only edges S_i T_j have nonzero midpoint data;
    the 1/4 there cancels the 4 in the P2 edge function. Shared triangular
    faces see the same three edge coefficients, even across a staircase.
    """
    v = tet_vertices(k)
    inv = np.linalg.inv(np.column_stack((np.ones(4), v)))
    a = np.column_stack((np.ones(len(x)), x)) @ inv
    result = np.zeros((4, len(x), 3))
    for i, j in product(np.flatnonzero(v[:, 0]), np.flatnonzero(v[:, 1])):
        t = bern(2)((v[i, 2] + v[j, 2]) / 2)
        result[0] += np.outer(a[:, i] * a[:, j], t)
        result[1:] += (inv[1:, i, None] * a[:, j] + inv[1:, j, None] * a[:, i])[
            ..., None
        ] * t
    return result


def shapes(x, k):
    u, v, t = x.T
    bary = np.stack([1 - u - v, u, v], axis=1)
    dl = np.array([[-1.0, 1, 0], [-1.0, 0, 1], [0.0, 0, 0]])
    i, j = np.array([[0, 1, 2, 0, 0, 1], [0, 1, 2, 1, 2, 2]])
    f = 1 + (i != j)
    tri = bary[:, i] * bary[:, j] * f
    dt = (bary[:, i] * dl[:, None, j] + bary[:, j] * dl[:, None, i]) * f
    z = bern(2)(t)
    b = np.empty((4, len(x), 6, 3))
    b[0] = tri[..., None] * z[:, None, :]
    b[1:] = dt[..., None] * z[:, None, :]
    b[3] += tri[..., None] * bern(2)(t, 1)[:, None, :]
    if k is not None:
        # Keep F(u,0,t)+F(0,v,t)-F(0,0,t) exactly, including the
        # degree-3/4 extension of both prescribed rectangular traces.
        diff = 2 * uv_extension(x, k) - b[:, :, 5, :]
        b[:, :, [0, 3, 4, 5], :] += (
            diff[:, :, None, :] * np.array([1, -1, -1, 1])[:, None]
        )
    z1 = bern(1)(t)
    hat = np.empty((4, len(x), 2, 3))
    hat[0] = z1[:, :, None] * bary[:, None, :]
    hat[1:] = z1[:, :, None] * dl[:, None, None, :]
    hat[3] += bern(1)(t, 1)[:, :, None] * bary[:, None, :]
    return b.reshape(4, len(x), 18), hat.reshape(4, len(x), 6)


def evaluate(sec, x, k):
    y, j = sec.chart(x) if hasattr(sec, "chart") else geometry(sec.xyz, x)
    b, h = shapes(x, k)
    delta = np.concatenate((y[None], j.transpose(2, 0, 1))) - b @ (
        sec.affine() if hasattr(sec, "chart") else affine_nodes(sec.xyz)
    )
    corr = h[:, :, :, None] * delta[0, :, None, :]
    corr[1:] += h[0, :, :, None] * delta[1:, :, None, :]
    a = corr.reshape(4, len(x), 18) @ sec.stencil.reshape(18, -1)
    a[:, :, np.searchsorted(sec.cols, sec.ids)] += b
    grad = a[1:].transpose(1, 2, 0) @ np.linalg.inv(j)
    return y, j, a[0], grad
