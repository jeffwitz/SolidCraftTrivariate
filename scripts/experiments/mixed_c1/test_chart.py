"""Whole-face oracle and independent local recovery from Bernstein rows."""

import unittest
from dataclasses import replace
from math import factorial
from random import Random

from chart import CELLS, QQ, Chart, R, Recipe, axes
from sympy.polys.matrices import DomainMatrix


def recipe(rng):
    def n():
        return rng.randrange(1, 6)

    u, v, w = n(), n(), n()
    return Recipe(
        QQ(n(), 6),
        QQ(n(), 2),
        QQ(n(), 2),
        tuple(n() for _ in axes),
        ((n(), n(), 0), (0, n(), n()), (0, 0, n())),
        (u, v, w),
        (QQ(v + w, 32), QQ(-u, 32), QQ(-u, 32)),
        QQ(1, n() + 60),
        -n(),
        -n(),
    )


def rotate_scale(p):
    def move(v):
        return (v[2], v[0], v[1])

    return replace(
        p,
        origin=tuple(3 * a + b for a, b in zip(move(p.origin), (-17, 5, 39))),
        frame=tuple(tuple(3 * a for a in row) for row in move(p.frame)),
    )


def full_faces(chart, net):
    # Independent substitutions into each plane: evaluate the polynomial
    # and its ambient gradient identically, not the construction's split keys.
    for (a, b), face in chart.faces.items():
        axis = next(u for u in axes if face.diff(u))
        subst = [(axis, axis - face / face.diff(axis).LC)]
        curvature = False
        for key in chart.keys:
            diff = net[a].get(key, R.zero) - net[b].get(key, R.zero)
            if diff.compose(subst) or any(diff.diff(t).compose(subst) for t in axes):
                raise ValueError(f"not C1: {a} {b}")
            curvature |= bool(diff.diff(axis).diff(axis).compose(subst))
        if not curvature:
            raise ValueError("curvature locked")


def recovered(cell, rows):
    def simplex(deg, indices, values):
        p = R.one
        factor = factorial(deg)
        for a, b in zip((*indices, deg - sum(indices)), (*values, 1 - sum(values))):
            p *= b**a
            factor //= factorial(a)
        return p * factor

    result = {}
    for idx, (w, row) in rows.items():
        if cell == "hex":
            p = (
                simplex(4, idx[:1], axes[:1])
                * simplex(4, idx[1:2], axes[1:2])
                * simplex(4, idx[2:], axes[2:])
            )
        elif cell == "prism":
            p = simplex(4, idx[:2], axes[:2]) * simplex(4, idx[2:], axes[2:])
        else:
            p = simplex(4, idx, axes)
        for key, a in row.items():
            result[key] = result.get(key, R.zero) + p * (a * w)
    return result


def check(chart, full):
    net = {c: chart.numerators(c) for c in CELLS}
    full_faces(chart, net)
    if len(chart.keys) != 57:
        raise ValueError("wrong global dimension")
    targets = {}
    for cell in CELLS:
        p = (*chart.num[cell], chart.w)
        targets[cell] = [a * b for i, a in enumerate(p) for b in p[i:]]
    coeff = [chart.represent({c: targets[c][i] for c in CELLS}) for i in range(10)]
    for cell in CELLS:
        basis = net[cell]
        rows = chart.extract(cell)
        if len(basis) != 35 or sum(basis.values()) != chart.den:
            raise ValueError("partition")
        for f, co in zip(targets[cell], coeff):
            if sum(v * co[k] for k, v in basis.items()) != f:
                raise ValueError("P2 lost")
        if not full:
            continue
        powers = sorted({m for f in basis.values() for m in f})
        mat = DomainMatrix.from_list(
            [[f.get(m, QQ.zero) for m in powers] for f in basis.values()], QQ
        )
        if mat.rank() != 35:
            raise ValueError("local dependence")
        o, *tips = chart.frames[cell]
        uvw = [
            v + sum(u * (t[i] - v) for t, u in zip(tips, axes)) for i, v in enumerate(o)
        ]
        expected = {k: v.compose(list(zip(axes, uvw))) for k, v in basis.items()}
        if expected != recovered(cell, rows):
            raise ValueError("control recovery")


class Mixed(unittest.TestCase):
    def test_extract(self):
        p = recipe(Random(17))
        for copy in (p, rotate_scale(p)):
            check(Chart(copy), True)

    def test_generated(self):
        rng = Random(311928)
        for _ in range(50):
            p = recipe(rng)
            a, b = Chart(p), Chart(rotate_scale(p))
            check(a, False)
            check(b, False)
            for i, delta in enumerate((-17, 5, 39)):
                for k, v in b.xyz[i].items():
                    self.assertEqual(v, 3 * a.xyz[i - 1][k] + delta)

    def test_pure_bending(self):
        # Unit curvature with Poisson contraction; stress = diag(-E Z,0,0).
        nu = QQ(1, 3)
        trial = recipe(Random(888))
        for p in (trial, rotate_scale(trial)):
            chart = Chart(p)
            q = {
                c: (-X * Z, nu * Y * Z, (X**2 + nu * (Z**2 - Y**2)) / 2)
                for c, (X, Y, Z) in chart.num.items()
            }
            controls = [
                chart.represent({c: v[i] for c, v in q.items()}) for i in range(3)
            ]
            for c, (X, Y, Z) in chart.num.items():
                field = chart.numerators(c)
                G = ((-Z, 0, -X), (0, nu * Z, nu * Y), (X, -nu * Y, nu * Z))
                w = chart.w
                for row, co in zip(G, controls):
                    # Compare physical gradient via the chain rule, clearing W³.
                    u = sum(v * co[k] for k, v in field.items())
                    for t in axes:
                        lhs = w * u.diff(t) - 2 * u * w.diff(t)
                        rhs = sum(
                            r * (w * f.diff(t) - f * w.diff(t))
                            for r, f in zip(row, (X, Y, Z))
                        )
                        self.assertEqual(lhs, rhs)

    def test_curvature_and_control(self):
        chart = Chart(recipe(Random(1)))
        for (c, d), plane in chart.faces.items():
            if (c, d) != ("near", "far"):
                delta = chart.num[c][0] - chart.num[d][0]
                self.assertTrue(delta and not delta.rem(plane**2))
            pieces = dict.fromkeys(CELLS, chart.den)
            pieces[c] = pieces[c] + plane
            with self.assertRaisesRegex(ValueError, "incompatible"):
                chart.represent(pieces)
        # An admissible independent curvature change across the diagonal.
        pieces = dict.fromkeys(CELLS, R.zero)
        from chart import y

        pieces["far"] = y**2 * chart.faces["near", "far"] ** 2
        self.assertTrue(any(chart.represent(pieces).values()))

    def test_bad_jet(self):
        a = Chart(recipe(Random(66)))
        for (c, d), plane in a.faces.items():
            net = {k: a.numerators(k) for k in CELLS}
            # Vanishes on the target plane; not a first-jet match.
            net[c][a.constant] += plane
            with self.assertRaises(ValueError):
                full_faces(a, net)

    def test_refusals(self):
        p = recipe(Random(176))
        for change in (
            dict(a=0),
            dict(h=0),
            dict(turn_y=1),
            dict(b=-1),
            dict(shear=(1, 1, 1)),
            dict(rho=2),
            dict(frame=p.frame[::-1]),
        ):
            r = replace(p, **change)
            snapshot = repr(r)
            with self.assertRaises(ValueError):
                Chart(r)
            self.assertEqual(snapshot, repr(r))


if __name__ == "__main__":
    unittest.main()
