"""Physical first-jet star over a nonmatching turn and its two neighbors."""

from itertools import product
import numpy as np

from chain import powers
from chart import R, x, y, z
from elastic import integrate
from turn_elastic import polynomials, real
from star_geometry import construct


def contacts(a):
    # Pair complete face images or positive-area components of their overlay.
    # The lower collar separator need not be planar: require identical fields.
    for layer in range(2):
        yield ("core", 0, layer), ("core", 1, layer), x - a * y
        yield ("rim", 0, layer), ("rim", 1, layer), x if layer else None
        for i, j in [(0, 0), (0, 1), (1, 1)]:
            yield ("core", i, layer), ("rim", j, layer), y - 1
    for s in range(2):
        for r in ("core", "rim"):
            yield (r, s, 0), (r, s, 1), 2 * z - 1
    yield ("foot", 0, 0), ("foot", 1, 0), x
    for i, j in [(0, 0), (0, 1), (1, 1)]:
        yield ("core", i, 0), ("foot", j, 0), z


def cuts(keys, left):
    # (cell, parameter face, normalized physical coordinate, plane value).
    for key in keys:
        r, s, layer = key
        yield key, (0, s), x, (1 if s else left)
        if s and r != "rim":
            yield key, ((2, 1) if r == "foot" else (1, 0)), y, 0
        if r == "foot":
            yield key, (2, 0), y, 1
        if r == "rim" and not layer:
            yield key, (2, 0), z, 0


def trace_operator(mesh):
    """Sparse map to value and scaled transverse derivative on each cut."""
    from sympy.polys.matrices import DomainMatrix
    from sympy import QQ

    rows = {}
    for key, face, u, h in cuts(mesh.maps, mesh.turn.curve[0][0]):
        for i, col in enumerate(mesh.columns):
            p = col[key]
            for k, f in enumerate((p, p.diff(u))):
                for m, c in f.compose(u, h).items():
                    rows.setdefault((mesh.ids[key], face, k, m), {})[i] = c
    matrix = DomainMatrix(
        dict(enumerate(rows.values())), (len(rows), len(mesh.columns)), QQ
    )
    return tuple(rows), matrix


def certify(column, a, *, compact=False, left=None):
    for i, j, f in contacts(a):
        d = column[i] - column[j]
        if d and (f is None or d.rem(f * f)):
            raise ValueError("incompatible physical jets")
    if compact:
        for key, _, u, h in cuts(column, left):
            if column[key].rem((u - h) ** 2):
                raise ValueError("nonzero exterior jet")


def basis(t, a, keys):
    left = t.curve[0][0]

    def piece(f, regions, side=None):
        return {
            k: f if k[0] in regions and side in (None, k[1]) else R.zero for k in keys
        }

    common = [dict.fromkeys(keys, x**i * y**j * z**k) for i, j, k in powers(4)]
    curvature = [
        piece(z**2, ("foot",)),
        piece((1 - y) ** 2, ("rim",)),
        piece(((x - a * y) * z * (1 - y)) ** 2, ("core",), 1),
    ]
    mask = ((x - left) * (1 - x) * y) ** 2
    compact = []
    for region, wall, slope in [("foot", 1 - y, z), ("rim", z, y - 1)]:
        for f in (R.one, slope):
            compact.append(piece(mask * wall**2 * f, ("core", region)))
    for col in common + curvature:
        certify(col, a)
    for col in compact:
        certify(col, a, compact=True, left=left)
    return common + curvature + compact


def boundary(mesh):
    for cell in mesh.frames:
        (r, s, layer), _ = cell
        inner = {
            "core": {(0, 1 - s), (1, 1), (2, 0), (2, 1 - layer)},
            "foot": {(0, 1 - s), (1, 1)},
            "rim": {(0, 1 - s), (1, 0), (2, 1 - layer)},
        }
        for axis, h in product(range(3), range(2)):
            if (axis, h) in inner[r]:
                continue
            p = np.zeros(3)
            p[axis] = h
            u, v = np.eye(3)[[(axis + 1) % 3, (axis + 2) % 3]]
            if not h:
                u, v = v, u
            for i, j in [(u, u + v), (u + v, v)]:
                yield cell, np.array([p, p + i, p + j])


class Field:
    def __init__(self, mesh, cell, index):
        key = cell[0]
        self.ids = np.array([i for i in index if mesh.columns[i][key]])
        self.mapping = polynomials(mesh.maps[key], mesh.frame.dtype)
        self.values = polynomials(
            [mesh.columns[i][key] for i in self.ids], mesh.frame.dtype
        )
        self.mesh = mesh

    def evaluate(self, pts):
        q = self.mapping(pts)
        W = q[:, 0, 3:]
        P = q[:, 0, :3] / W
        J = (q[:, 1:, :3] - q[:, 1:, 3:] * P[:, None, :]) / W[:, None, :]
        v = self.values(P)
        # Never invert the singular parameter Jacobian, even at the rail.
        return (
            self.mesh.origin + P @ self.mesh.frame,
            J @ self.mesh.frame,
            v[:, 0],
            self.mesh.inverse @ v[:, 1:],
        )


class Star:
    def __init__(self, body, cells, divisions, *, extended=True):
        self.extended = extended
        dtype = np.longdouble if extended else float
        t, a, self.ids, self.maps = construct(body, cells, divisions)
        self.turn, self.alpha = t, a
        self.frame = np.array([[real(v) for v in row] for row in t.triad], dtype=dtype)
        self.origin = np.array([real(v) for v in t.origin], dtype=dtype)
        self.inverse = (self.frame / np.sum(self.frame**2, axis=1)[:, None]).T
        self.frames = {
            (k, "hex"): np.vstack((np.zeros(3), np.eye(3))) for k in self.maps
        }
        self.columns = basis(t, a, self.maps)
        self.keys = range(len(self.columns))

    def solve(self, n, E, nu, loads, *, residual_limit):
        if not (0 < residual_limit < 1 and E > 0 and -1 < nu < 0.5 and n >= 5):
            raise ValueError("invalid material or rule")
        return integrate(
            self, n, E, nu, loads.body, loads.traction, residual_limit, Field, boundary
        )
