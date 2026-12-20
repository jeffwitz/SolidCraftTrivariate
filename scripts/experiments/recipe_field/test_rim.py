"""Independent checks of the round-sector substitutions; no C5 solve needed."""

import unittest
from itertools import product
from types import SimpleNamespace
import numpy as np
from src.exact.bernstein import Q
from rim_geometry import bounds, leg_check
from rim_elements import shapes, rule, geometry, evaluate, pieces, tet_vertices
from rim_space import Sector, Mixed, trace_panel
from rim_split import partition, FAN
from maps import constitutive


def patch(pts):
    s = Sector((), np.arange(6).reshape(2, 3), pts.astype(float), [])
    s.ids = np.arange(18)
    m = SimpleNamespace(sectors=[s], affine=np.zeros((18, 3)))
    Mixed.gradients(m)
    return s, m.affine


def rational(r, length, slope):
    return np.array(
        [
            [[0, 0, t], [r, 0, t + offset], [0, r, t]]
            for t, offset in [(0, 0), (length, slope)]
        ],
        dtype=object,
    ) * Q(1)


class MixedRound(unittest.TestCase):
    def test_seeded_regular_sections(self):
        rng = np.random.default_rng(59123)
        for i in range(50):
            radius, length = map(int, rng.integers(1, 18, 2))
            length += radius
            slope = (-1) ** i * radius
            p = rational(radius, length, slope)
            scale = Q(int(rng.integers(1, 20)), 8)
            shift = np.array(rng.integers(-100, 101, 3).tolist(), object)
            for reverse in (False, True):
                x = (
                    p
                    if not reverse
                    else np.roll(p[::-1], 1 + i % 2, axis=2) * scale + shift
                )
                sec, _ = patch(x)
                low, _ = bounds(x, sec.signs)
                factor = scale if reverse else 1
                self.assertEqual(
                    low, min(length, length + slope) * radius**2 * factor**3
                )
                v = Q(int(rng.integers(1, 63)), 64)
                a = (1 - v) * (1 + v) / (1 + v * v)
                b = v * (1 + a)
                self.assertEqual(a * a + b * b, 1)
                t = float(v)
                xyz, _ = geometry(sec.xyz, np.array([[1 - t, t, 0.37]]))
                vals = np.array(
                    [
                        [
                            radius * float(a),
                            radius * float(b),
                            (0.63 if reverse else 0.37) * (length + slope * float(a)),
                        ]
                    ]
                )
                if reverse:
                    vals = np.roll(vals, 1 + i % 2, axis=1) * float(
                        scale
                    ) + shift.astype(float)
                np.testing.assert_allclose(xyz, vals, atol=1.0e-12, rtol=0)

    def test_sheared_quarter_disk_energy(self):
        # Cylinder radius 2 with length 5+r; integral r dA=R^3/3.
        sec, xyz = patch(rational(2, 5, 2))
        exact = 5 * np.pi + 8 / 3
        affine = np.array([[2, -1, 0.3], [0.6, 1, 1], [1, 0.4, -1]])
        state = xyz @ affine.T + np.array([0.5, -1, 2])
        density = np.sum(affine * constitutive(affine)) / 2
        for mode in "WM":
            energy = volume = 0.0
            for k in pieces(sec, mode):
                x, w, d = rule(k, 13, sec.signs)
                y, j, b, g = evaluate(sec, x, k)
                grad = state.T @ g
                self.assertLess(abs(grad - affine).max(), 1.0e-11)
                self.assertLess(
                    abs(b @ state - y @ affine.T - [0.5, -1, 2]).max(), 1.0e-11
                )
                weights = w * np.linalg.det(j @ d)
                volume += weights.sum()
                energy += weights @ np.sum(grad * constitutive(grad), axis=(1, 2)) / 2
            self.assertLess(abs(volume / exact - 1), 1.0e-11)
            self.assertLess(abs(energy / (exact * density) - 1), 1.0e-11)

    def test_unisolvence_and_restriction(self):
        # 18 canonical prism sites are also the vertices and edge midpoints
        # of the three-tet complex, including the three face diagonals.
        pts, rows = [], []
        for k in range(3):
            corners = tet_vertices(k)
            x = np.array([(a + b) / 2 for a, b in product(corners, repeat=2)])
            b, _ = shapes(x, k)
            np.testing.assert_allclose(b[0], shapes(x, None)[0][0], atol=1.0e-13)
            pts.extend(x)
            rows.extend(b[0])
            interior = rule(k, 3, 1)[0]
            self.assertGreater(
                abs(shapes(interior, None)[0][0] - shapes(interior, k)[0][0]).max(),
                1.0e-3,
            )
        self.assertEqual(len(np.unique(pts, axis=0)), 18)
        self.assertEqual(np.linalg.matrix_rank(rows), 18)
        for k in range(3):
            x = rule(k, 4, 1)[0]
            b = shapes(x, k)[0]
            for i, delta in enumerate(np.eye(3) * 1.0e-6):
                central = (
                    shapes(x + delta, k)[0][0] - shapes(x - delta, k)[0][0]
                ) / 2.0e-6
                np.testing.assert_allclose(b[1 + i], central, atol=5.0e-10, rtol=0)

    def test_actual_piecewise_traces(self):
        x = np.linspace(0, 1, 7)
        for leg in (1, 2):
            # Use barycentric membership, independent of the diagonal split
            # logic in the traction quadrature. Test both sides on ties.
            pts = np.zeros((len(x) ** 2, 3))
            pts[:, leg - 1], pts[:, 2] = np.array(list(product(x, x))).T
            hit = np.zeros(len(pts), bool)
            for k in range(3):
                v = tet_vertices(k)
                bary = (pts - v[0]) @ np.linalg.inv(v[1:] - v[0])
                inside = (bary.min(1) >= -1.0e-14) & (bary.sum(1) <= 1 + 1.0e-14)
                hit |= inside
                a, b = shapes(pts, k)[0][0], shapes(pts, None)[0][0]
                np.testing.assert_allclose(a[inside], b[inside], atol=1.0e-14, rtol=0)
                if leg == 2 and k == 1:
                    # No 2-D face here: extrapolating the middle polynomial
                    # to the whole other leg gives a spurious trace failure.
                    self.assertGreater(abs(a[~inside] - b[~inside]).max(), 0.1)
            self.assertTrue(hit.all())
            r = np.array([[0, 0], [0.75, 0.75]])
            t = np.array([[0, 1], [0, 1]])
            self.assertEqual(np.linalg.matrix_rank(trace_panel(leg, r, t)), 9)

    def test_near_misses_atomic(self):
        for p in (rational(2, 2, -2), rational(2, 5, 3), rational(0, 1, 0)):
            before = p.copy()
            with self.assertRaises(ValueError):
                bounds(p, 1)
            np.testing.assert_array_equal(p, before)
        p = rational(2, 5, 1)
        with self.assertRaises(ValueError):
            bounds(p, -1)
        with self.assertRaises(ValueError):
            rule(0, 3, 0)
        with self.assertRaises(ValueError):
            trace_panel(1, np.zeros((2, 2)), np.eye(2))
        r = np.array([[0, 0], [1, 1]], object) * Q(1)
        net = np.full((2, 2, 4), Q(1), object)
        with self.assertRaises(ValueError):
            leg_check(net, p, 1, r, r.T)

    def test_four_prism_cover(self):
        panels = []
        for leg, c in [(1, 0.875), (2, 0.5)]:
            for a, b in [(0, c), (c, 1)]:
                panels.append((None, None, leg, np.array([[a, b], [a, b]]), None))
        verts = partition(SimpleNamespace(panels=panels))
        total = 0
        for tri in FAN:
            x = verts[list(tri)]
            det = np.linalg.det(x[1:] - x[0])
            self.assertGreater(det, 0)
            total += det
        self.assertAlmostEqual(total, 1.0)
        panels[-1] = (None, None, 2, np.array([[0.51, 1.0], [0.51, 1.0]]), None)
        with self.assertRaises(ValueError):
            partition(SimpleNamespace(panels=panels))
