"""Opt-in larger local Neumann patch, no change to the full native solver."""

from itertools import product
import numpy as np
from sympy import Matrix

from chart import axes, x
from elastic import integrate
from exterior import discover, transmit
from star import Field, Star, boundary as core_boundary
from star_geometry import controls, upper_section


def check_map(net, rails, width):
    X, Y, Z, W = net
    if not rails:
        if W != 1:
            raise ValueError("requires regular polynomial neighbor")
        J = Matrix([[f.diff(t).as_expr() for t in axes] for f in (X, Y, Z)])
        if min(controls(x.ring.from_expr(J.det()))) <= 0:
            raise ValueError("uncertified neighbor")
    else:
        if rails != [[[1, True], [2, True]]] or X.rem(W):
            raise ValueError("unsupported protected neighbor")
        L = X.exquo(W)
        if any(L.diff(t) for t in axes[1:]) or min(controls(L.diff(x))) <= 0:
            raise ValueError("unsupported rail extrusion")
        upper_section((Y, Z, W), width)


def boundary(mesh):
    for cell, tri in core_boundary(mesh.inner):
        # All core cuts are now covered. Only retain physical faces.
        (d,) = np.flatnonzero(np.ptp(tri, axis=0) == 0)
        if (mesh.inner.ids[cell[0]], d, int(tri[0, d])) not in mesh.ring.internal:
            yield cell, tri
    for i in mesh.ring.maps:
        for d, h in product(range(3), range(2)):
            if (i, d, h) in mesh.ring.internal:
                continue
            p = np.eye(3)[d] * h
            u, v = np.eye(3)[[(d + 1) % 3, (d + 2) % 3]]
            if not h:
                u, v = v, u
            for a, b in [(u, u + v), (u + v, v)]:
                yield (i, "hex"), np.array([p, p + a, p + b])


class Patch:
    def __init__(self, body, cells, divisions, *, extended=True, end_faces=()):
        self.extended = extended
        self.inner = m = Star(body, cells, divisions, extended=extended)
        self.frame, self.inverse, self.origin = m.frame, m.inverse, m.origin
        self.ring = r = discover(m, body, cells, end_faces)
        width = m.maps["rim", 0, 0][1].diff(axes[1])
        for i, net in r.maps.items():
            check_map(net, cells[i]["rails"], width)
        self.columns = transmit(m, r)
        self.maps = {**m.maps, **r.maps}
        self.keys = range(len(self.columns))
        self.frames = {
            (k, "hex"): np.vstack((np.zeros(3), np.eye(3))) for k in self.maps
        }

    def solve(self, n, E, nu, loads, *, residual_limit):
        if not (0 < residual_limit < 1 and E > 0 and -1 < nu < 0.5 and n >= 5):
            raise ValueError("invalid material or rule")
        return integrate(
            self, n, E, nu, loads.body, loads.traction, residual_limit, Field, boundary
        )
