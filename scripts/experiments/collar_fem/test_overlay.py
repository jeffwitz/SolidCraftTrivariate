"""Independent polynomial moments and known-area crossed partitions."""

import unittest
import numpy as np
import pickle
from overlay import integrate, common


def grids(rng):
    s = np.linspace(0, 1, 4)
    x, y = np.meshgrid(s, s, indexing="ij")
    # Horizontal curved interface and transverse collinear-in-Y cubic.
    cut = rng.uniform(0.25, 0.75, 4)
    col = rng.uniform(0.2, 0.8)
    m = rng.uniform(0.7, 1.3, 4)
    first = (
        np.array(
            [
                np.stack([x, y * cut[:, None], np.ones_like(x)], 2),
                np.stack([x, 1 - (1 - y) * (1 - cut[:, None]), np.ones_like(x)], 2),
            ]
        )
        * m[None, None, :, None]
    )
    second = np.array(
        [
            np.stack([x * col, y, np.ones_like(x)], 2),
            np.stack([col + x * (1 - col), y, np.ones_like(x)], 2),
        ]
    )
    return first, second, cut, col


def ref(p, t):
    # Direct cubic evaluator, independent of production inversion.
    def b(x):
        return np.array(
            [(1 - x) ** 3, 3 * (1 - x) ** 2 * x, 3 * (1 - x) * x * x, x**3]
        ).T

    v = np.einsum("ui,uj,ijk->uk", b(t[:, 0]), b(t[:, 1]), p)
    return v[:, :2] / v[:, 2:]


def check(a, b, cut, col, scale, shift):
    data, _ = integrate(a, b, 16)
    assert len(data) == 4
    # Independently integrate the cut over the two x ranges in power form.
    p, q, r, s = cut
    prim = np.polynomial.Polynomial(
        [p, 3 * (q - p), 3 * (p - 2 * q + r), s - 3 * r + 3 * q - p]
    ).integ()
    for i, j, u, v, w in data:
        left, right = [(0, col), (col, 1)][j]
        lower = prim(right) - prim(left)
        target = lower if i == 0 else right - left - lower
        assert np.all(w > 0)
        np.testing.assert_allclose(w.sum(), target * scale**2, rtol=1e-10)
        np.testing.assert_allclose(ref(a[i], u), ref(b[j], v), atol=1e-10, rtol=0)
        pts = (ref(b[j], v) - shift) / scale
        assert (pts[:, 0] >= left).all() and (pts[:, 0] <= right).all()


class TestOverlay(unittest.TestCase):
    def test_seeded(self):
        rng = np.random.default_rng(62521)
        for _ in range(50):
            a, b, cut, col = grids(rng)
            check(a, b, cut, col, 1.0, np.zeros(2))
            shift = rng.normal(size=2)
            scale = rng.uniform(0.1, 10)
            # Permute the ambient axes, working in the transported plane.
            axes = np.roll(np.eye(3), 1, axis=0)[:, :2]
            for h in (a, b):
                world = (h[..., :2] * scale + shift * h[..., 2, None]) @ axes.T
                h[..., :2] = world @ axes
            check(a, b, cut, col, scale, shift)

    def test_reentrant_graph(self):
        a, b, _, _ = grids(np.random.default_rng(33))
        s = np.linspace(0, 1, 4)[:, None]
        p = np.array([0.4, 0.95, 0.05, 0.6])
        b[0, :, :, 0] = s * p
        b[1, :, :, 0] = p + (1 - p) * s
        data, _ = integrate(a, b, 18)
        self.assertAlmostEqual(
            sum(w.sum() for i, j, u, v, w in data if j == 0), 0.5, places=9
        )
        for i, j, u, v, w in data:
            np.testing.assert_allclose(ref(a[i], u), ref(b[j], v), atol=1e-10)

    def test_refusals(self):
        a, b, _, _ = grids(np.random.default_rng(320))
        bad = b.copy()
        bad[0, 1, 1, 2] = 0
        for x, y in [(a, b[:1]), (a, bad), (a, b[[0, 0, 1]]), (a[::-1, ::-1], b)]:
            orig = pickle.dumps((x, y))
            with self.assertRaises(ValueError):
                integrate(x, y, 14)
            self.assertEqual(pickle.dumps((x, y)), orig)

    def test_part(self):
        from experiment import prepare
        from domain_fit import retained, collar

        m, rm, ties, s, j, d = prepare()
        # Coarse rational strip: unconstrained Newton used to oscillate
        # between the endpoints for three legitimate quadrature points.
        _, _, coarse = retained(m, rm, 1)
        cf = collar(s, j, d, False)
        self.assertTrue(list(common(ties, coarse, cf, 14, {})))
        _, _, charts = retained(m, rm, 2)
        f = collar(s, j, d, True)
        for q in (14, 20):
            log = {}
            seen = set()
            for k, a, u, b, v, w in common(ties, charts, f, q, log):
                self.assertTrue(np.all(w > 0))
                seen.add((k, id(a), id(b)))
                for cell, t in [(a, u), (b, v)]:
                    self.assertTrue(np.all((t >= 0) & (t <= 1)))
            self.assertEqual(len(seen), sum(d["pairs"] for d in log.values()))
            for d in log.values():
                for key in ("retained", "collar"):
                    self.assertLess(d[key]["relative_L1"], 1e-7)
