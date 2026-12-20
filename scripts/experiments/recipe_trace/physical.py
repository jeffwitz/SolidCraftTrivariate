"""Scalar functions, including the L0 correction, in physical coordinates.

p == 0: double readout; p prime: image of the exact rational construction.
The level-zero interpolation defect vanishes at all local nodes. Hence
nodal data of a proposed physical field are necessary, not a choice of fit.
"""

from functools import lru_cache
from itertools import product
import numpy as np
from src.exact.modular import mod, inv3, reciprocal, image, tensor, dyadic
from domain import reference, polys
from maps import array


def fit(m, x, i, p):
    planar = i in m.plane
    ring = m.adj[i]
    use = sorted(m.plane[i] if planar else ring)
    t = mod(x[use] - x[i], p)
    if planar and t[:, 2].any():
        raise ValueError("not a plane")
    w = mod(t.T * reciprocal((t * t).sum(1), p), p)
    g = mod(w @ t, p)
    if planar:
        g[2, 2] = 1
    a = mod(inv3(g, p) @ w, p)
    if planar:
        extra = sorted(ring - set(use))
        b = mod(x[extra] - x[i], p)
        z = b[:, 2]
        if any(z == 0):
            raise ValueError("missing in-plane edge or bad prime")
        normal = mod(z * reciprocal(z @ z, p), p)
        a[2] = mod(mod(-normal @ b[:, :2], p) @ a[:2], p)
        a = np.column_stack((a, np.outer([0, 0, 1], normal)))
        use += extra
    return m.vertex[[i] + use], np.column_stack((mod(-a.sum(1), p), a))


def chart(net, values, p):
    h = mod(values @ net, p)
    w = reciprocal(h[0, :, 3:], p)
    x = mod(h[0, :, :3] * w, p)
    j = mod(mod(h[1:, :, :3] - x * h[1:, :, 3:], p) * w, p)
    return x, j.transpose(1, 2, 0)


@lru_cache(None)
def at_nodes(degrees, prism, p):
    sites = reference(prism)[2]
    if p:
        return tensor(degrees, (sites * 2).astype(int), 2, p)[0]
    return array(degrees, sites)[0]


def lattice(tri, d):
    return np.array(
        [(i, j) for i, j in product(range(d + 1), repeat=2) if not tri or i + j <= d],
        int,
    )


@lru_cache(None)
def tab(prism, degrees, p, shape, raw):
    r = np.frombuffer(raw, float).reshape(shape)
    if p:
        grid = (4 * r).astype(int)
        if not np.array_equal(grid, 4 * r):
            raise ValueError("not on quarter lattice")
        geo = tensor(degrees, grid, 4, p)
    else:
        geo = array(degrees, r)
    b, h = polys(prism, r)
    b = b @ reference(prism)[3]
    if p:
        b, h = dyadic(b, p), dyadic(h, p)
    return geo, b, h


def base(c, r, p):
    r = np.ascontiguousarray(r, float)
    return tab(c.prism, c.degree, p, r.shape, r.tobytes())


def make(m, p):
    x = image(m.xyz, p)
    stencils = [fit(m, x, i, p) for i in range(len(x))]
    nodes = np.zeros((m.n, 3), x.dtype)
    known = np.zeros(m.n, bool)
    for c in m.cells:
        c.degree = tuple(d - 1 for d in c.net.shape[:3])
        c.h = image(c.net.reshape(-1, 4), p)
        v = mod(at_nodes(c.degree, c.prism, p) @ c.h, p)
        c.coords = mod(v[:, :3] * reciprocal(v[:, 3:], p), p)
        e = abs(nodes[c.ids] - c.coords)[known[c.ids]]
        if e.size and e.max() > (0 if p else 1e-8):
            raise ValueError("nodal trace")
        nodes[c.ids] = c.coords
        known[c.ids] = True
        c.cols = np.unique(np.concatenate([c.ids] + [stencils[i][0] for i in c.v]))
        c.local = np.searchsorted(c.cols, c.ids)
        a = np.zeros((len(c.v), 3, len(c.cols)), x.dtype)
        for k, i in enumerate(c.v):
            v, g = stencils[i]
            a[k][:, np.searchsorted(c.cols, v)] = g
        c.fit = a.reshape(-1, len(c.cols))
    if not known.all():
        raise ValueError("unreachable nodes")
    return nodes


def evaluate(c, r, p=0, hats=None):
    geo, b, h = base(c, r, p)
    if hats is not None:
        h = hats(c, r, h)
    x, j = chart(c.h, geo, p)
    if not p and not (np.linalg.det(j) > 0).all():
        raise ValueError("nonpositive map")
    d = mod(np.concatenate([x[None], j.transpose(2, 0, 1)]) - b @ c.coords, p)
    # Product rule for (G-I2 G) times the multilinear vertex fit.
    a = h[:, :, :, None] * d[0, :, None, :]
    a[1:] += h[0, :, :, None] * d[1:, :, None, :]
    u = mod(a.reshape(4, len(r), -1), p) @ c.fit
    u[:, :, c.local] += b
    u = mod(u, p)
    grad = mod(u[1:].transpose(1, 2, 0) @ inv3(j, p), p)
    return x, j, u[0], grad, b, d


def params(poly, uv):
    tangent = poly[[1, -1]] - poly[0]
    return poly[0] + uv @ tangent, tangent


def group(pair):
    a, b = [f[0] for f in pair]
    zone = (
        "plug" if a.plug and b.plug else ("mantle" if a.plug or b.plug else "retained")
    )
    kind = "".join(sorted("W" if c.prism else "H" for c in (a, b)))
    return zone + "-" + kind + ("-tri" if len(pair[0][2]) == 3 else "")


def defect(pair, uv, p=0):
    cols = np.union1d(*(c.cols for c, _, _ in pair))
    jump = np.zeros((len(uv), len(cols), 4), np.int64 if p else float)
    for k, (c, _, poly) in enumerate(pair):
        r, t = params(poly, uv)
        x, j, u, g, _, _ = evaluate(c, r, p)
        frame = mod(j @ t.T, p)
        if not k:
            y = x
            basis = frame
        elif max(abs(x - y).max(), abs(frame - basis).max()) > (0 if p else 1e-8):
            raise ValueError(("map or clock mismatch", c.key))
        ix = np.searchsorted(cols, c.cols)
        jump[:, ix, 0] += (1 - 2 * k) * u
        jump[:, ix, 1:] += (1 - 2 * k) * g
    tang = mod(jump[:, :, 1:] @ basis, p)
    if p and (np.any(jump[:, :, 0] % p) or np.any(tang)):
        raise ValueError("not C0")
    return cols, mod(jump, p), basis, y, tang


def monomials(x, p):
    return mod(x[:, [0, 1, 2, 0, 0, 1]] * x[:, [0, 1, 2, 1, 2, 2]], p)
