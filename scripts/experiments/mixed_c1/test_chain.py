"""Manufactured traction tests: no known displacements enter the solver."""

import unittest
from dataclasses import replace
from random import Random

import numpy as np

from chain import Chain, Shape, Span
from chart import QQ, x
from elastic import quadrature, solve

E, NU = 7.0, 0.3
G = E / (2 * (1 + NU))
LAM = E * NU / ((1 + NU) * (1 - 2 * NU))
TOL = 1e-8


def cases():
    rng = Random(485761)
    for i in range(50):
        spans = []
        right = bool(i % 2)
        for k in range(rng.randint(2, 5)):
            b = (
                spans[-1].b
                if k and (right == bool(k % 2))
                else QQ(rng.randint(3, 5), 4)
            )
            spans.append(
                Span(
                    QQ(rng.randint(3, 6), 4),
                    QQ(rng.randint(2, 4), 6),
                    QQ(rng.randint(3, 5), 4),
                    b,
                    QQ(rng.randint(-3, 3), 64),
                )
            )
        base = Shape(
            rho=QQ(rng.randint(-2, 3), 96),
            cy=QQ(rng.randint(0, 3), 32),
            cz=QQ(rng.randint(0, 3), 32),
            first_peak_right=right,
        )
        yield spans, base


def transformed(shape):
    return replace(shape, origin=(7, -2, 5), frame=((0, 0, 3), (3, 0, 0), (0, 3, 0)))


class Patch:
    def __init__(self, mesh, shape):
        self.origin = np.array(shape.origin, float)
        frame = np.array(shape.frame, float)
        self.scale = np.linalg.norm(frame[:, 0])
        self.rotation = frame / self.scale
        a = float(mesh.cuts[1])
        self.station = a / (1 + float(shape.rho) * a)

    def position(self, X):
        return (X - self.origin) @ self.rotation / self.scale

    def body(self, X):
        q = np.zeros((len(X), 3, 3))
        active = self.position(X)[:, 0] > self.station
        q[active, :, 2] = -2 * (LAM + 2 * G) * self.rotation[:, 0] / self.scale
        return q

    def stress(self, X):
        # Uniaxial tension, pure bending and a C1 piecewise quadratic
        # displacement u_a = scale * positive_part(a-station)^2.
        local = self.position(X)
        axis = self.rotation[:, 0]
        aa = np.outer(axis, axis)
        hinge = 2 * np.maximum(local[:, 0] - self.station, 0)
        return np.stack(
            (
                np.broadcast_to(aa, (len(X), 3, 3)),
                -local[:, 2, None, None] * aa,
                hinge[:, None, None] * (LAM * np.eye(3) + 2 * G * aa),
            ),
            axis=-1,
        )

    def traction(self, X, n):
        return np.einsum("pijr,pj->pir", self.stress(X), n)


def stress(grad):
    eps = (grad + grad.swapaxes(1, 2)) / 2
    trace = np.einsum("piir->pr", eps)
    return 2 * G * eps + LAM * np.eye(3)[None, :, :, None] * trace[:, None, None, :]


def inside_faces(mesh):
    for a, b in mesh.faces:
        i, c = a
        j, d = b
        lo, hi = mesh.cuts[i : i + 2]
        s = mesh.spans[i]
        if i != j:
            yield (
                a,
                b,
                np.array(
                    [[hi, -0.37, -0.46 if c == "hex" else float(s.b) * 0.71]], float
                ),
            )
        else:
            # Independently identify each actual face by intersecting vertex sets.
            A, B, D, E, C, S = (
                (0, 0, 0),
                (1, 0, 0),
                (0, 0, -1),
                (1, 0, -1),
                (0, 0, s.b),
                (s.a, s.h, 0),
            )
            tab = {
                "hex": {A, B, D, E, (0, -1, 0), (1, -1, 0)},
                "prism": {A, B, C, (0, -1, 0), (1, -1, 0)},
                "near": {A, B, D, S},
                "far": {B, E, D, S},
                "cap": {A, C, B, S},
            }
            p = np.array(sorted(tab[c] & tab[d]), float)
            p[:, 0] = float(lo) + float(hi - lo) * (
                1 - p[:, 0] if mesh.mirror[i] else p[:, 0]
            )
            yield a, b, (p + p.mean(0)) / 2


def exercise(spans, shape, n=8):
    mesh = Chain(spans, shape)
    ref = Patch(mesh, shape)
    sol = solve(mesh, n, E, NU, ref.body, ref.traction, residual_limit=TOL)
    paired = sum(a[0] != b[0] and a[1] == "prism" for a, b in mesh.faces)
    assert len(mesh.keys) == 25 + 32 * len(spans) - 9 * paired
    diff = np.zeros(3)
    jump = np.zeros(3)
    peak = np.ones(3)
    for cell in mesh.frames:
        pts, _ = quadrature(mesh, cell, 3)
        X, _, grad = sol.sample(cell, pts)
        exact = ref.stress(X)
        diff = np.maximum(diff, np.max(abs(stress(grad) - exact), axis=(0, 1, 2)))
        peak = np.maximum(peak, np.max(abs(exact), axis=(0, 1, 2)))
    for a, b, pts in inside_faces(mesh):
        X, u, ga = sol.sample(a, pts)
        Y, v, gb = sol.sample(b, pts)
        np.testing.assert_allclose(X, Y, atol=TOL, rtol=0)
        np.testing.assert_allclose(u, v, atol=TOL, rtol=TOL)
        jump = np.maximum(jump, np.max(abs(stress(ga) - stress(gb)), axis=(0, 1, 2)))
    if not (
        np.all(diff / peak < TOL) and np.all(jump / peak < TOL) and np.all(sol.work > 0)
    ):
        raise AssertionError((diff / peak, jump / peak, sol.work))
    return sol, diff / peak, jump / peak


def pair(i):
    spans, shape = list(cases())[i]
    a = exercise(spans, shape)[0]
    b = exercise(spans, transformed(shape))[0]
    np.testing.assert_allclose(b.work, 27 * a.work, rtol=TOL, atol=0)


def example():
    spans = [
        Span(1, QQ(1, 2), 1, 1, QQ(1, 12)),
        Span(QQ(3, 2), QQ(1, 3), 1, 1, -QQ(1, 16)),
        Span(QQ(3, 4), QQ(2, 3), QQ(3, 4), QQ(5, 4), QQ(1, 16)),
        Span(1, QQ(1, 2), 1, QQ(5, 4), -QQ(1, 12)),
    ]
    return spans, Shape(rho=QQ(1, 32), cy=QQ(1, 16), cz=QQ(1, 8))


class Joined(unittest.TestCase):
    def test_patch(self):
        spans, shape = example()
        for trial in (shape, transformed(shape)):
            a = exercise(spans, trial)[0]
            b = exercise(spans, trial, 10)[0]
            np.testing.assert_allclose(a.work, b.work, rtol=TOL, atol=0)

    def test_transfer(self):
        from sympy.polys.matrices import DomainMatrix

        from chart import CELLS, R

        spans, shape = example()
        for sh in (shape, transformed(shape)):
            chain = Chain(spans, sh)
            for i, span in enumerate(spans):
                local, xyz, T = chain.local_controls(i)
                matrix = DomainMatrix.from_list(
                    [[v[k] for k in local.keys] for v in T.values()], QQ
                )
                self.assertEqual(matrix.shape, (57, 57))
                self.assertEqual(matrix.rank(), 57)
                u = (x - chain.cuts[i]) / span.width
                if chain.mirror[i]:
                    u = 1 - u
                for c in CELLS:
                    basis = {k: p.compose(x, u) for k, p in local.numerators(c).items()}
                    den = local.den.compose(x, u)
                    targets = [f * chain.w for f in chain.xyz[i, c]] + [
                        chain.columns[i, c].get(k, R.zero) for k in T
                    ]
                    for v, f in zip([*xyz, *T.values()], targets, strict=True):
                        recovered = sum(v[k] * p for k, p in basis.items())
                        self.assertEqual(recovered * chain.w**2, den * f)

    def test_section_energy(self):
        # Y shear alone changes neither volume nor the moment about Z=0.
        # In a cone the area and second moment scale as r² and r⁴.
        spans, _ = example()
        vol = sum(s.width * (1 + s.b * QQ(1, 2)) * (1 + s.h * QQ(1, 3)) for s in spans)
        moment = sum(
            s.width * (QQ(1, 3) + s.b**3 * QQ(1, 12)) * (1 + s.h * QQ(1, 5))
            for s in spans
        )
        for sh, factor in ((Shape(), 1), (transformed(Shape()), 27)):
            sol = exercise(spans, sh)[0]
            expected = factor * np.array([vol, moment], float) / (2 * E)
            np.testing.assert_allclose(sol.work[:2], expected, atol=0, rtol=TOL)

    def test_mutations(self):
        spans, shape = example()
        mesh = Chain(spans, shape)
        for a, b in mesh.faces:
            if a[0] == b[0]:
                continue
            row = mesh.columns[b]
            key = next(iter(row))
            old = row[key]
            row[key] = old + x - mesh.cuts[b[0]]
            with self.assertRaisesRegex(ValueError, "field jet"):
                mesh.audit()
            row[key] = old
        # Move the whole downstream region by a linear hinge. Values match,
        # every internal patch still matches, only the targeted seam loses C1.
        from chart import z

        for i in range(1, len(spans)):
            for geometry in (False, True):
                mesh = Chain(spans, shape)
                for (j, c), row in mesh.columns.items():
                    if j < i:
                        continue
                    t = x - mesh.cuts[i]
                    if geometry:
                        X, Y, Z = mesh.xyz[j, c]
                        mesh.xyz[j, c] = (X, Y + t, Z)
                    elif mesh.mirror[i]:
                        row["artificial"] = t
                    elif c in ("prism", "cap"):
                        # Leave even the adjacent hex/hex join unchanged.
                        row["artificial"] = t * z**2
                with self.assertRaisesRegex(
                    ValueError, "geometry jet" if geometry else "field jet"
                ):
                    mesh.audit()

    def test_input(self):
        spans, shape = example()
        for inp, sh in [
            ([replace(spans[0], b=2), *spans[1:]], shape),
            ([replace(spans[0], width=0), *spans[1:]], shape),
            (spans, replace(shape, rho=-1)),
            (spans, replace(shape, cz=-1)),
        ]:
            snapshot = repr((inp, sh))
            with self.assertRaises(ValueError):
                Chain(inp, sh)
            self.assertEqual(snapshot, repr((inp, sh)))
        mesh = Chain(spans, shape)
        with self.assertRaisesRegex(ValueError, "unbalanced"):
            solve(
                mesh,
                6,
                E,
                NU,
                lambda X: np.ones((len(X), 3, 1)),
                lambda X, n: np.zeros((len(X), 3, 1)),
                residual_limit=TOL,
            )

    def test_generated(self):
        from multiprocessing import get_context

        with get_context("spawn").Pool(4) as pool:
            pool.map(pair, range(50), chunksize=1)


if __name__ == "__main__":
    unittest.main()
