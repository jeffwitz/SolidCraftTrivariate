"""Local analysis copy of a ruled turn and a straight continuation."""

from dataclasses import dataclass
from itertools import product

import numpy as np
from mixed_bernstein import axial_c1, box_coefficients
from sympy import QQ, Matrix

from chain import powers
from chart import R, dot, x, y, z


def difference(a, b):
    return tuple(i - j for i, j in zip(a, b, strict=True))


def blocks(parent, side):
    if parent["degrees"] != [3, 1, 1] or side["axis"] != 0:
        raise ValueError("not an axial cubic")
    ids = []
    for k, (d, row) in enumerate(zip(parent["degrees"], parent["knots"], strict=True)):
        knots = [QQ(*a) for a in row]
        cuts = sorted(set(knots))
        if knots != [cuts[0]] + [v for v in cuts for _ in range(d)] + [cuts[-1]] or (
            cuts[0],
            cuts[-1],
        ) != (0, 1):
            raise ValueError("not full Bezier spans")
        if k == 0:
            i = len(cuts) - 2 if side["upper"] else 0
        else:
            a, b = (QQ(*v) for v in side["domain"][k - 1])
            i = cuts.index(a)
            if i >= len(cuts) - 1 or cuts[i + 1] != b:
                raise ValueError("partial knot span")
        ids.append(range(d * i, d * i + d + 1))
    net = np.asarray(parent["controls"], object).reshape(*parent["shape"], 4)[
        np.ix_(*ids)
    ]
    w = net[0, 0, 0, 3]
    if w <= 0 or not np.all(net[..., 3] == w):
        raise ValueError("nonconstant gauge")
    return {
        ijk: tuple(QQ(int(a), int(w)) for a in net[ijk][:3])
        for ijk in product(range(4), range(2), range(2))
    }


def recognize(pp, link):
    a, b = link["first"], link["second"]
    if not a["upper"]:
        a, b = b, a
    if (
        not a["upper"]
        or b["upper"]
        or a["parent"] == b["parent"]
        or any(link["orientation"].values())
    ):
        raise ValueError("orientation")
    left, right = [blocks(pp[t["parent"]], t) for t in (a, b)]
    origin = right[0, 0, 0]
    triad = tuple(
        difference(right[i], origin) for i in [(3, 0, 0), (0, 1, 0), (0, 0, 1)]
    )
    if Matrix(triad).det() <= 0 or any(
        dot(e, f) for i, e in enumerate(triad) for f in triad[i + 1 :]
    ):
        raise ValueError("not an oriented cuboid")

    def local(p):
        return tuple(dot(difference(p, origin), e) / dot(e, e) for e in triad)

    curve = [local(left[i, 0, 0])[:2] for i in range(4)]
    for i, j, k in left:
        u, v = curve[i]
        if local(left[i, j, k]) != (u, 1 if j else v, k) or local(right[i, j, k]) != (
            QQ(i, 3),
            j,
            k,
        ):
            raise ValueError("not a ruled extrusion")
    if (
        curve[-1] != (0, 0)
        or not 0 < curve[0][1] < 1
        or any(u >= v or w < t for (u, w), (v, t) in zip(curve, curve[1:]))
    ):
        raise ValueError("not a monotone descending turn")
    return Turn(origin, triad, tuple(curve))


@dataclass(frozen=True)
class Turn:
    origin: tuple
    triad: tuple
    curve: tuple

    def maps(self, alpha=None):
        bs = next(axial_c1([0, 1], 3, x))
        X, Y = (sum(bs[i] * p[j] for i, p in enumerate(self.curve)) for j in (0, 1))
        if alpha is None:
            return ((X, Y + y * (1 - Y), z), (x, y, z))
        if not 0 < alpha < 1:
            raise ValueError("shift outside neighbor")
        top = self.curve[0][0] * (1 - x) + alpha * x
        return (
            (X + y * (top - X), Y + y * (1 - Y), z),
            (x + alpha * y * (1 - x), y, z),
        )

    def certificate(self, alpha):
        # For J = [X_u X_v;Y_u Y_v] plus orthogonal extrusion, bound
        # kappa² by ||J||_F² ||adj(J)||_F² / det(J)² on the closed cubes.
        a, b, c = (dot(t, t) for t in self.triad)
        bounds = []
        for X, Y, _ in self.maps(alpha):
            A, B, C, D = X.diff(x), X.diff(y), Y.diff(x), Y.diff(y)
            det = box_coefficients(A * D - B * C, (5, 1, 0))
            if min(det) <= 0:
                raise ValueError("uncertified determinant")
            norm = max(
                box_coefficients(a * (A * A + B * B) + b * (C * C + D * D), (6, 2, 0))
            )
            bounds.append(
                (norm + c)
                * (norm * c + a * b * max(det) ** 2)
                / (a * b * c * min(det) ** 2)
            )
        return max(bounds)

    def choose(self, divisions):
        if divisions < 2:
            raise ValueError("empty budget")
        options = []
        for i in range(1, divisions):
            a = QQ(i, divisions)
            try:
                bound = self.certificate(a)
            except ValueError:
                continue
            options.append((bound, a))
        if not options:
            raise ValueError("no certified split")
        bound, a = min(options)
        if bound >= self.certificate(None):
            raise ValueError("no improvement in bound")
        return a


def candidates(body, divisions):
    pp = {p["id"]: p for p in body["parents"]}
    if body["embedded_edges"] or len(pp) != len(body["parents"]):
        raise ValueError("unsupported incidences")
    out = []
    for i, link in enumerate(body["interfaces"]):
        try:
            t = recognize(pp, link)
            a = t.choose(divisions)
        except ValueError:
            continue
        out.append((t.certificate(None) / t.certificate(a), i, t, a))
    return sorted(out, reverse=True)


def space(turn, alpha, mode):
    # x,y,z in this routine are normalized *physical* coordinates.
    g = x - alpha * y
    left = turn.curve[0][0]
    common = [
        (2 * x - 1) ** i * (2 * y - 1) ** j * (2 * z - 1) ** k for i, j, k in powers(4)
    ]
    if mode == "free":
        # Shared value + slope; independent curvature on each side.
        common = [
            g**i * (2 * y - 1) ** j * (2 * z - 1) ** k for i, j, k in powers(4) if i < 2
        ]
        extra = []
        for width, side in [(left - alpha, 0), (1, 1)]:
            for i, j, k in powers(2):
                f = (
                    (g / width) ** 2
                    * (2 * g / width - 1) ** i
                    * (2 * y - 1) ** j
                    * (2 * z - 1) ** k
                )
                extra.append((f, R.zero) if not side else (R.zero, f))
    elif mode == "bridge":
        extra = [(R.zero, g * g * z * z * (1 - y) ** 2)]
    elif mode == "compact":
        # Double zeros on every attachment plane. The common modes
        # transmit nonzero value and normal slope across the new separator.
        mask_left = z**2 * (1 - y) ** 2 * (x - left) ** 2
        mask_right = z**2 * (1 - y) ** 2 * y**2 * (1 - x) ** 2
        e = mask_left * y**2 * (1 - x) ** 2
        extra = [
            (e, e),
            (g * e, g * e),
            (g * g * mask_left, R.zero),
            (R.zero, g * g * mask_right),
        ]
    else:
        raise ValueError("unknown mode")
    for a, b in extra:
        if (b - a).rem(g * g):
            raise ValueError("C1 mismatch")
        if mode != "free" and (b - a).rem(z * z * (1 - y) ** 2):
            raise ValueError("unprotected crossing")
        if mode == "compact" and (a.rem(mask_left) or b.rem(mask_right)):
            raise ValueError("attachment mismatch")
    return [*zip(common, common), *extra]
