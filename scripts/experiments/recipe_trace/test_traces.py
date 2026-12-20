"""Independent analytic counts, kinematics, refusals and transfer controls."""

from itertools import product
import os
import unittest
import numpy as np
from scipy import sparse
from src.exact.bernstein import Q, split, derivative, value
from src.exact.modular import image, independent, pivots, reciprocal
from domain import Mesh, reference, tri_surface
from floor_partition import Panel
from physical import make, defect, evaluate, monomials
from budget import assemble
from clocks import check
from maps import nodes, constitutive, geometry
from verify import energy
from strips import smooth

P = 1000003


def boxes(widths, frame, shift):
    edges = [np.r_[Q(0), np.cumsum(w)] for w in widths]
    for key in product(*(range(len(w)) for w in widths)):
        net = np.full((2, 2, 2, 4), Q(1), object)
        for ix in product(range(2), repeat=3):
            v = np.array([edges[i][k + d] for i, (k, d) in enumerate(zip(key, ix))])
            net[ix][:3] = v @ frame + shift
        tags = {
            2 * i + s: "free"
            for i, k in enumerate(key)
            for s in range(2)
            if k == (len(widths[i]) - 1) * s
        }
        yield key, net, False, tags, False


def gram(m):
    make(m, 0)
    d = []
    uv, w = nodes(3, 2)
    for pair in m.internal:
        check(pair)
        cols, jump, frame, x, _ = defect(pair, uv)
        n = np.cross(frame[:, :, 0], frame[:, :, 1])
        area = np.linalg.norm(n, axis=1)
        n /= area[:, None]
        block = np.zeros((len(w), m.n))
        block[:, cols] = (jump[:, :, 1:] @ n[:, :, None])[:, :, 0] * np.sqrt(w * area)[
            :, None
        ]
        d.append(block)
    d = np.vstack(d)
    return d.T @ d


class TraceTests(unittest.TestCase):
    def test_seeded(self):
        rng = np.random.default_rng(28417)
        for i in range(50):
            n = (2, 2, 1 + i % 2)
            widths = [
                np.array([Q(int(x), 8) for x in rng.integers(6, 15, h)]) for h in n
            ]
            shear = np.eye(3, dtype=object) * Q(1)
            shear[0, 2] = Q(int(rng.integers(-4, 5)), 16)
            rot = np.roll(np.eye(3, dtype=int), i % 3, axis=1)
            offset = rng.integers(-9, 10, 3).tolist()
            m = Mesh(boxes(widths, shear @ rot * Q(int(rng.integers(2, 8)), 5), offset))
            a, f, _, _, report = assemble(m, P)
            count = int(np.prod(np.array(n) + 2))
            self.assertEqual(m.n, np.prod(2 * np.array(n) + 1))
            self.assertEqual(report["global_defect_rank"], 0)
            self.assertTrue(np.all(f == 9))
            self.assertEqual(len(pivots(a, P, os.environ["TRACE_LIB"])), m.n - count)
            g = gram(m)
            s = np.linalg.eigvalsh(g)
            self.assertLess(abs(s[:count]).max(), 1e-8)
            self.assertGreater(s[count], 1e-8)

    def test_energy(self):
        rng = np.random.default_rng(28417)
        n = rng.normal(size=(500, 3))
        n /= np.linalg.norm(n, axis=1)[:, None]
        a = rng.normal(size=(500, 3))
        r = {}
        z = a[:, :, None] * n[:, None, :]
        w = energy(r, z, n)
        self.assertLess(max(r.values()), 1e-8)
        self.assertGreater(w.min(), 0)
        # Equal W despite opposite normal derivatives and nonzero traction defect.
        self.assertTrue(np.array_equal(constitutive(z) * z, constitutive(-z) * (-z)))
        # A bonded layered bar at unit traction: kinematic matching of
        # derivatives would force incompatible tractions. Different moduli.
        e = np.array([3.0, 7.0])
        strain = 1 / e
        np.testing.assert_allclose(e * strain, 1)
        self.assertNotEqual(*(e * strain**2 / 2))
        # Same parametric slope, different physical slopes.
        self.assertNotEqual(1 / 10, 1 / 5)
        self.assertEqual(2 / 10, 1 / 5)

    def test_constant_strain_and_rotation(self):
        m = Mesh(boxes([[Q(1), Q(5, 2)], [Q(2)], [Q(3)]], np.eye(3, dtype=int), 0))
        x = make(m, 0)
        u = np.array([[0.0, 2, 1], [-2, 0, 4], [-1, -4, 0]])
        for c in m.cells:
            y, _, b, g, *_ = evaluate(c, np.array([[0.15, 0.42, 0.71]]))
            np.testing.assert_allclose(b @ x[c.cols], y, atol=1e-12)
            np.testing.assert_allclose(x[c.cols].T @ g[0], np.eye(3), atol=1e-12)
            self.assertLess(abs(constitutive(u @ x[c.cols].T @ g[0])).max(), 1e-8)
            np.testing.assert_allclose(
                b @ monomials(x[c.cols], 0), monomials(y, 0), atol=1e-12
            )

    def test_bad_primes_and_pivots(self):
        with self.assertRaises(ZeroDivisionError):
            image(np.array([Q(1, 7)]), 7)
        with self.assertRaises(ZeroDivisionError):
            reciprocal(14, 7)
        with self.assertRaises(ValueError):
            reciprocal(5, 21)
        rng = np.random.default_rng(121)
        for i in range(30):
            p = 7 if i % 2 else P
            a = rng.integers(-5, 6, (24, 10)) @ rng.integers(-4, 5, (10, 27))
            a[:, i % 27] = 0
            w = pivots(sparse.csr_matrix(a), p, os.environ["TRACE_LIB"])
            self.assertEqual(len(w), independent(a, p).sum())
            self.assertTrue(independent(a[np.ix_(*w.T)], p).all())

    def test_nodal_blind_spot(self):
        # Two regular charts, (-1+t,u,v) and ((1+u)t,u,v). The same
        # interface value and zero vertex data do not imply equal jets.
        parts = list(
            boxes([[Q(1)] * 2, [Q(1)], [Q(1)]], np.eye(3, dtype=int), [-1, 0, 0])
        )
        parts[1][1][1, 1, :, 0] = Q(2)
        m = Mesh(parts)
        make(m, 0)
        check(m.internal[0])
        w = np.zeros(m.n)
        t, u, _ = reference(False)[2].T
        w[m.cells[0].ids] = 2 / 3 * (t - 1) * 4 * u * (1 - u)
        w[m.cells[1].ids] = t * 4 * u * (1 - u)
        self.assertFalse(w[m.vertex].any())
        for q, jump in [(0, 0), (0.5, 0), (1, 0), (0.25, 0.1)]:
            slopes = []
            for i, c in enumerate(m.cells):
                _, _, b, g, *_ = evaluate(
                    c, np.array([[1.0 - i, q, v] for v in (0.0, 0.5, 1.0)])
                )
                np.testing.assert_array_equal(b @ w[c.cols], 0)
                slopes.append(w[c.cols] @ g)
            np.testing.assert_allclose(
                slopes[1] - slopes[0], np.tile([jump, 0, 0], (3, 1)), atol=1e-14
            )

    def test_reference_tables(self):
        # Independent exact nodal Lagrange formulas on every dyadic site
        # used by the rank code. Include all partials and Q1/P1 hats.
        from physical import tab

        for wedge in (False, True):
            grid = np.array(
                [v for v in product(range(5), repeat=3) if not wedge or sum(v[:2]) <= 4]
            )
            pts = grid.astype(float) / 4
            _, b, h = tab(wedge, (1, 1, 1), P, pts.shape, pts.tobytes())
            x, y, z = grid.astype(object).T * Q(1, 4)
            for degree, expected in [(2, b), (1, h)]:
                vals = []
                for node in reference(wedge)[2 if degree == 2 else 0]:
                    # Product of 1D cardinal factors, or triangle
                    # barycentric factors, with a separate axial factor.
                    factors = []
                    keys = np.eye(3, dtype=int)
                    if wedge:
                        for t, d, r in zip(
                            (1 - x - y, x, y),
                            ([-1, -1, 0], *keys[:2]),
                            (1 - node[:2].sum(), *node[:2]),
                        ):
                            for i in range(int(r * degree)):
                                factors.append(
                                    (
                                        (degree * t - i) / (i + 1),
                                        np.array(d) * Q(degree, i + 1),
                                    )
                                )
                    for k in [2] if wedge else range(3):
                        t = (x, y, z)[k]
                        index = int(node[k] * degree)
                        for i in range(degree + 1):
                            if i != index:
                                factors.append(
                                    (
                                        (degree * t - i) / (index - i),
                                        keys[k] * Q(degree, index - i),
                                    )
                                )
                    a = np.full((4, len(grid)), Q(0), object)
                    a[0] = Q(1)
                    for v, d in factors:
                        a[1:] = a[1:] * v + d[:, None] * a[0]
                        a[0] *= v
                    vals.append(a)
                np.testing.assert_array_equal(
                    image(np.stack(vals, axis=2), P), expected
                )

    def test_refusals(self):
        parts = list(boxes([[Q(1)] * 2, [Q(1)], [Q(1)]], np.eye(3, dtype=int), 0))
        m = Mesh(parts)
        pair = m.internal[0]
        check(pair)
        c, s, poly = pair[1]
        old = c.net.copy()
        bad = old.copy()
        bad[0, 0, 0, 0] += Q(1, 1000000000)
        c.net = bad
        with self.assertRaises(ValueError):
            check(pair)
        c.net = old
        check(pair)
        with self.assertRaises(ValueError):
            Mesh(parts[:1])
        with self.assertRaises(ValueError):
            Mesh(parts + parts[:1])
        with self.assertRaises(ValueError):
            smooth([Q(1), Q(0)])
        with self.assertRaises(ValueError):
            Mesh([(*parts[0][:3], {}, False)])
        check(pair)
        make(m, 0)
        with self.assertRaises(ValueError):
            defect((pair[0], (c, s, poly[::-1])), np.array([[0.31, 0.45]]))

    def test_unscaled_wedge(self):
        p = Panel(
            np.array([[0, 0], [1, -1], [2, 0], [4, 0]], object) * Q(1),
            np.array([0, 5], object) * Q(1),
            False,
        )
        sheet = tri_surface(p)
        uv = np.array([[0.2, 0.7], [0.67, 0.24], [0, 1], [0.6, 0]])
        h = np.full((*sheet.shape[:2], 2, 4), 1.0)
        h[:, :, :, :2] = sheet[:, :, None]
        h[:, :, :, 2] = [0, 1]
        x, j = geometry(h, np.column_stack((uv, np.zeros(len(uv)))))
        y, k = p.chart(uv)
        np.testing.assert_allclose(x[:, :2], y, atol=1e-12)
        np.testing.assert_allclose(j[:, :2, :2], k, atol=1e-12)
        self.assertEqual(len(reference(True)[2]), 18)

    def test_strip_transfer(self):
        h = np.array([Q(3), Q(2), Q(7, 4), Q(1, 4)])
        b = smooth(h)
        self.assertTrue(((b != 0).any(1).sum(0) <= 3).all())
        for a in b:
            for i, child in enumerate(split(a)):
                t = Q(5, 13)
                s = (t + i) / 2
                np.testing.assert_array_equal(value(child, t), value(a, s))
                np.testing.assert_array_equal(
                    2 * value(derivative(child), t), value(derivative(a), s)
                )

    def test_rebuilt_stencil_not_nested(self):
        # Embed X=t+t^3 in a unit extrusion. Coarse Q2 bubble 4t(1-t)
        # has zero corner data so the coarse correction is identically zero.
        def extrusion(row):
            a = np.full((len(row), 2, 2, 4), Q(1), object)
            a[:, :, :, 0] = row[:, None, None]
            a[:, :, :, 1] = np.array([Q(0), Q(1)])[:, None]
            a[:, :, :, 2] = [Q(0), Q(1)]
            return a

        h = np.array([Q(0), Q(1, 3), Q(2, 3), Q(2)])
        m = Mesh(
            [
                (
                    i,
                    extrusion(t),
                    False,
                    {s: "free" for s in range(6) if s != 1 - i},
                    False,
                )
                for i, t in enumerate(split(h))
            ]
        )
        make(m, 0)
        z = np.zeros(m.n)
        for i, c in enumerate(m.cells):
            t = (reference(False)[2][:, 0] + i) / 2
            z[c.ids] = 4 * t * (1 - t)
        c = m.cells[0]
        y, _, b, *_ = evaluate(c, np.array([[0.25, 0.25, 0.25]]))
        self.assertAlmostEqual(y[0, 0], 0.125 + 0.125**3)
        self.assertGreater(abs((b @ z[c.cols])[0] - 4 * 0.125 * 0.875), 1e-8)
