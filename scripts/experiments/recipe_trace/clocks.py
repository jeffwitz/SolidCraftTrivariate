"""Exact shared geometry, node correspondence and incidence of the new copy."""

import numpy as np
from src.exact.bernstein import Q, basis, interpolation
from src.exact.box_bounds import same
from domain import reference
from physical import lattice, params


def chart_face(c, poly):
    # Standard axis faces, including two wedge legs and the extension of a
    # wedge cap. Both cap restrictions have the same polynomial extension.
    a, b, d = poly[[0, 1, -1]]
    t = b - a
    u = d - a
    if np.count_nonzero(t) == np.count_nonzero(u) == 1:
        i, j = abs(t).argmax(), abs(u).argmax()
        k = 3 - i - j
        return c.net.transpose(i, j, k, 3)[:: t[i], :: u[j], -a[k]]
    # A wedge diagonal (u+v=1) has a degree bound equal to the sum
    # of the two tensor degrees. Interpolate the exact restriction.
    if not c.prism or len(poly) != 4:
        raise ValueError("unsupported face clock")
    n, m = c.net.shape[0] - 1, c.net.shape[1] - 1
    p = n + m
    h = []
    for i in range(p + 1):
        x = Q(i, p)
        z = basis(n, x) @ c.net.reshape(n + 1, -1)
        h.append(basis(m, 1 - x) @ z.reshape(m + 1, -1))
    r = (interpolation(p) @ np.array(h)).reshape(p + 1, -1, 4)
    if a[0]:
        r = r[::-1]
    if a[2]:
        r = r[:, ::-1]
    return r.swapaxes(0, 1) if t[2] else r


def trace_nodes(c, poly):
    sites = reference(c.prism)[2]
    r, _ = params(poly, lattice(len(poly) == 3, 2) / 2)
    mask = (r[:, None, :] == sites).all(2)
    if not np.all(mask.sum(1) == 1):
        raise ValueError("trace permutation")
    return c.ids[mask.argmax(1)]


def check(pair):
    (a, _, s), (b, _, t) = pair
    if not np.array_equal(trace_nodes(a, s), trace_nodes(b, t)):
        raise ValueError("trace node mismatch")
    if len(s) == 3:
        if not (a.prism and b.prism and np.array_equal(s[:, :2], t[:, :2])):
            raise ValueError("wedge cap clocks")
        left, r = a.net[:, :, -s[0, 2]], b.net[:, :, -t[0, 2]]
    else:
        left, r = chart_face(a, s), chart_face(b, t)
    if not same(left, r):
        raise ValueError(("incompatible face maps", a.key, b.key))
    # Opposite interior half-spaces in the oriented reference cells.
    signs = []
    for c, _, v in pair:
        center = reference(c.prism)[0].sum(0) - len(c.v) * v[0]
        signs.append(np.cross(v[1] - v[0], v[-1] - v[0]) @ center)
    if signs[0] * signs[1] >= 0:
        raise ValueError("same side")
