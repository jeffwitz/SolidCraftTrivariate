"""Experimental conforming field on one regular mixed macro-chart. Exact QQ."""

from dataclasses import dataclass
from itertools import product

from sympy import QQ, Matrix
from sympy.polys.rings import ring

R, x, y, z = ring("x,y,z", QQ)
axes = (x, y, z)
CELLS = ("hex", "prism", "near", "far", "cap")
POS_Z = {"prism", "cap"}
POS_Y = {"near", "far", "cap"}


def rational(a):
    if isinstance(a, float):
        raise ValueError("use exact input")
    return QQ.convert(a)


def dot(a, b):
    return sum(u * v for u, v in zip(a, b, strict=True))


def at(f, p):
    return f.evaluate(list(zip(axes, p, strict=True)))


@dataclass(frozen=True)
class Recipe:
    # The upper pyramid complex has apex (a,h,0); the prism height is b.
    a: object
    h: object
    b: object
    origin: tuple
    frame: tuple
    covector: tuple
    shear: tuple
    rho: object
    turn_z: object = 0
    turn_y: object = 0


def cells(a, h, b):
    if not (0 < a < 1 and h > 0 and b > 0):
        raise ValueError("invalid base or cap")
    A, B, C, D, E, P = (
        (0, 0, 0),
        (1, 0, 0),
        (0, 0, b),
        (0, 0, -1),
        (1, 0, -1),
        (a, h, 0),
    )
    # Origin plus tips of the three coordinate directions in local order.
    return dict(
        hex=((0, -1, -1), (1, -1, -1), D, (0, -1, 0)),
        prism=(A, B, C, (0, -1, 0)),
        near=(A, B, D, P),
        far=(B, E, D, P),
        cap=(A, C, B, P),
    )


def shape(r, degree, cut):
    f = (1 + r) / 2
    return r**2 * f ** (degree - 2) if cut and degree >= 2 else f**degree


def modes(cell):
    # x,y,z here are formal coordinates r,s,t, not physical coordinates.
    for i, j, k in product(range(5), repeat=3):
        if i + j + k > 4:
            continue
        upper = cell in POS_Y
        diag = upper and j == 2 and k == 2
        key = (
            i,
            j,
            k,
            cell in POS_Z if i >= 2 else None,
            upper if j >= 2 else None,
            cell == "far" if diag else None,
        )
        yield key, shape(x, i, True) * shape(y, j, True) * shape(z, k, diag)


def expansion(f, local):
    # Triangular change of basis via the leading monomial.
    coef = {}
    while f:
        index = f.LM
        key, p = local[index]
        v = f.LC / p.LC
        f = f - p * v
        coef[key] = v
    return coef


class Chart:
    def __init__(self, recipe):
        a, h, b = map(rational, (recipe.a, recipe.h, recipe.b))
        self.frames = cells(a, h, b)
        verts = (
            list(product([0, 1], [-1, 0], [-1, 0]))
            + [(0, j, b) for j in (-1, 0)]
            + [(a, h, 0)]
        )
        L = z + 1 - x - (1 - a) * y / h
        self.faces = {
            ("hex", "prism"): z,
            ("hex", "near"): y,
            ("hex", "far"): y,
            ("prism", "cap"): y,
            ("near", "cap"): z,
            ("near", "far"): L,
        }
        U, V, T = max(1, b), max(1, h), max(abs(at(L, p)) for p in verts)
        self.coord = (z / U, y / V, L / T)
        self.inverse = (1 + U * x - (1 - a) * V * y / h - T * z, V * y, U * x)
        o, covector, d = [
            tuple(map(rational, v))
            for v in (recipe.origin, recipe.covector, recipe.shear)
        ]
        A = tuple(tuple(map(rational, row)) for row in recipe.frame)
        if (
            len(A) != 3
            or len(o) != 3
            or any(len(row) != 3 for row in A)
            or Matrix(A).det() <= 0
        ):
            raise ValueError("nonpositive frame")
        if dot(covector, d) != 0:
            raise ValueError("not a transverse shear")
        t = dot(axes, covector)
        w = 1 + t * rational(recipe.rho)
        floor = min(at(w, p) for p in verts)
        if floor <= 0:
            raise ValueError("projective pole")
        cz, cy = map(rational, (recipe.turn_z, recipe.turn_y))
        if cz * d[2] < 0 or cy * d[1] < 0:
            raise ValueError("uncertified turn")
        self.w = w
        self.num = {}
        for cell in CELLS:
            shift = (
                t**2
                + (cz * z**2 if cell in POS_Z else 0)
                + (cy * y**2 if cell in POS_Y else 0)
            )
            p = [u + shift * v for u, v in zip(axes, d, strict=True)]
            self.num[cell] = tuple(w * v + dot(p, row) for v, row in zip(o, A))
        self.den = w * w
        self.eps = QQ.convert(floor) ** 2 / 35
        self.raw = {c: dict(modes(c)) for c in CELLS}
        self.constant = next(iter(self.raw["hex"]))
        self.keys = list(dict.fromkeys(k for row in self.raw.values() for k in row))
        self.local = {
            c: {k[:3]: (k, p) for k, p in row.items()} for c, row in self.raw.items()
        }
        self.weight_modes = self._expand(dict.fromkeys(CELLS, self.den))
        if not self.weight_modes[self.constant]:
            raise ValueError("dependent normalization")
        self.xyz = [
            self.represent({c: col[i] * w for c, col in self.num.items()})
            for i in range(3)
        ]

    def _expand(self, pieces):
        if pieces.keys() != self.frames.keys():
            raise ValueError("incomplete cell set")
        out = {}
        for cell, f in pieces.items():
            if any(sum(k) > 4 for k in f):
                raise ValueError("outside quartic space")
            coef = expansion(f.compose(list(zip(axes, self.inverse))), self.local[cell])
            for k in self.raw[cell]:
                v = coef.get(k, QQ.zero)
                if out.setdefault(k, v) != v:
                    raise ValueError("incompatible shared jet")
        return out

    def represent(self, pieces):
        """Controls for piecewise quartic numerators over the squared weight."""
        v = self._expand(pieces)
        w = self.weight_modes
        c = v[self.constant] / w[self.constant]
        return {
            k: c if k == self.constant else c + (a - c * w[k]) / self.eps
            for k, a in v.items()
        }

    def numerators(self, cell):
        table = list(zip(axes, self.coord))
        q = {
            k: f.compose(table) * self.eps
            for k, f in self.raw[cell].items()
            if k != self.constant
        }
        q[self.constant] = self.den - sum(q.values())
        return q

    def extract(self, cell):
        from mixed_bernstein import extraction

        return extraction(
            self.frames[cell],
            self.numerators(cell),
            self.den,
            (1, 1, 1) if cell == "hex" else (2, 1) if cell == "prism" else (3,),
            4,
        )
