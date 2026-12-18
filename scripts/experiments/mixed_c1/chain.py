"""Exact signed modal assembly of fitted mixed macro-charts on an axial strip."""

from dataclasses import dataclass
from itertools import product

from mixed_bernstein import axial_c1
from sympy import Matrix, Symbol, legendre

from chart import CELLS, POS_Y, POS_Z, QQ, R, cells, dot, rational, x, y, z


@dataclass(frozen=True)
class Span:
    width: object
    a: object
    h: object
    b: object
    bend: object = 0


@dataclass(frozen=True)
class Shape:
    origin: tuple = (0, 0, 0)
    frame: tuple = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    rho: object = 0
    cy: object = 0
    cz: object = 0
    first_peak_right: bool = True


def powers(p):
    return ((i, j, k) for i, j, k in product(range(p + 1), repeat=3) if i + j + k <= p)


def stack(cuts, degree):
    # Tensor factors limited by *total* degree. At most one global
    # polynomial for degree zero and two for degree one along the strip.
    rows = [{} for _ in cuts[1:]]
    for j, k in product(range(degree + 1), repeat=2):
        p = degree - j - k
        if p < 0:
            continue
        yz = R.from_expr(legendre(j, Symbol("y")) * legendre(k, Symbol("z")))
        for row, bs in zip(rows, axial_c1(cuts, p, x), strict=True):
            row.update({(j, k, i): v * yz for i, v in bs.items()})
    return rows


def lift(span, mirror, lo, hi):
    origin, step = (hi, lo - hi) if mirror else (lo, hi - lo)
    frames = cells(span.a, span.h, span.b)
    for c, frame in frames.items():
        vs = [(origin + step * u, v, t) for u, v, t in frame]
        if mirror:  # swap simplex directions; for a box swap two axes
            vs[1], vs[2] = vs[2], vs[1]
        frames[c] = tuple(vs)
    u = (x - origin) / step
    return frames, u, z + 1 - u - (1 - span.a) * y / span.h


def geometry(shape, w, bend):
    o = tuple(map(rational, shape.origin))
    M = tuple(tuple(map(rational, row)) for row in shape.frame)
    if (
        len(M) != 3
        or any(len(row) != 3 for row in M)
        or len(o) != 3
        or Matrix(M).det() <= 0
    ):
        raise ValueError("invalid frame")
    cy, cz = rational(shape.cy), rational(shape.cz)
    if min(cy, cz) < 0:
        raise ValueError("uncertified turn")
    for c in CELLS:
        v = (
            x,
            y + bend + (cy * y * y if c in POS_Y else 0),
            z + (cz * z * z if c in POS_Z else 0),
        )
        yield c, tuple(a * w + dot(row, v) for a, row in zip(o, M))


def assembled(i, c, H, P, u, L):
    # H=Q, P=Q+z²R, N=Q+y²T, F=N+αy²L², C=P+y²T+βy²z².
    q = {("H", key): v for key, v in H.items()}
    if c in POS_Z:
        q.update({key: v * z * z for key, v in P.items()})
    if c in POS_Y:
        q.update(
            {("T", i, a, b, d): y**2 * u**a * y**b * z**d for a, b, d in powers(2)}
        )
    if c == "far":
        q["F", i] = y * y * L * L
    if c == "cap":
        q["C", i] = y * y * z * z
    return q


class Chain:
    def __init__(self, spans, shape=Shape()):
        self.spans = [
            Span(*(rational(v) for v in (s.width, s.a, s.h, s.b, s.bend)))
            for s in spans
        ]
        if len(self.spans) < 2 or not isinstance(shape.first_peak_right, bool):
            raise ValueError("invalid chain")
        cuts = [QQ.zero]
        self.mirror = []
        for i, s in enumerate(self.spans):
            if s.width <= 0:
                raise ValueError("invalid width")
            cuts.append(cuts[-1] + s.width)
            self.mirror.append(shape.first_peak_right != bool(i % 2))
        self.cuts = cuts
        self.w = 1 + rational(shape.rho) * x
        if 1 + rational(shape.rho) * cuts[-1] <= 0:
            raise ValueError("projective pole")
        self.frames = {}
        self.xyz = {}
        self.columns = {}
        self.faces = {}
        H = stack(cuts, 4)
        P = self._prisms()
        v = d = R.zero
        for i, s in enumerate(self.spans):
            frames, u, L = lift(s, self.mirror[i], cuts[i], cuts[i + 1])
            t = x - cuts[i]
            bend = v + t * d + t * t * s.bend
            v = v + d * s.width + s.bend * s.width**2
            d = d + 2 * s.width * s.bend
            for c, nums in geometry(shape, self.w, bend):
                self.frames[i, c] = frames[c]
                self.xyz[i, c] = nums
                self.columns[i, c] = assembled(i, c, H[i], P[i], u, L)
            for a, b, g in [
                ("hex", "prism", z),
                ("near", "cap", z),
                ("hex", "near", y),
                ("hex", "far", y),
                ("prism", "cap", y),
                ("near", "far", L),
            ]:
                self.faces[(i, a), (i, b)] = g
            if i:
                self.faces[(i - 1, "hex"), (i, "hex")] = t
                if not self.mirror[i]:
                    self.faces[(i - 1, "prism"), (i, "prism")] = t
        self.keys = list(dict.fromkeys(k for row in self.columns.values() for k in row))
        self.audit()

    def _prisms(self):
        result = []
        while len(result) < len(self.spans):
            i = len(result)
            end = i + 1
            if self.mirror[i] and end < len(self.spans):
                if self.spans[i].b != self.spans[end].b:
                    raise ValueError("unmatched prism face")
                end += 1
            for row in stack(self.cuts[i : end + 1], 2):
                result.append({("P", i, k): v for k, v in row.items()})
        return result

    def audit(self):
        for (a, b), g in self.faces.items():
            sq = g * g
            left, right = self.columns[a], self.columns[b]
            if any((u - v).rem(sq) for u, v in zip(self.xyz[a], self.xyz[b])):
                raise ValueError("geometry jet")
            if any(
                (left.get(k, R.zero) - right.get(k, R.zero)).rem(sq)
                for k in left.keys() | right.keys()
            ):
                raise ValueError("field jet")

    def local_controls(self, i):
        """Pull back onto the positive 57-column basis, in canonical orientation.

        Use the returned *geometry controls*, not the auxiliary chart's identity
        geometry. A mirror reverses the axial coordinate; integration uses the
        two direction swaps in lift(), not the canonical ordering here.
        """
        from chart import Chart, Recipe

        if not (0 <= i < len(self.spans)):
            raise ValueError("invalid span")
        s = self.spans[i]
        lo, hi = self.cuts[i : i + 2]
        if self.mirror[i]:
            lo, hi = hi, lo
        t = lo + (hi - lo) * x
        w0 = self.w.compose(x, t).get((0, 0, 0), QQ.zero)
        rho = (hi - lo) * self.w.get((1, 0, 0), QQ.zero) / w0
        local = Chart(
            Recipe(s.a, s.h, s.b, (0, 0, 0), Shape().frame, (1, 0, 0), (0, 0, 0), rho)
        )

        def convert(row):
            return local.represent({c: q.compose(x, t) / w0**2 for c, q in row.items()})

        geometry = [
            convert({c: self.xyz[i, c][j] * self.w for c in CELLS}) for j in range(3)
        ]
        keys = dict.fromkeys(k for c in CELLS for k in self.columns[i, c])
        transfer = {
            k: convert({c: self.columns[i, c].get(k, R.zero) for c in CELLS})
            for k in keys
        }
        return local, geometry, transfer
