"""Finite checks independent of the FEM stations."""

import unittest
import numpy as np
import domain_fit as domain
import coupling
from experiment import prepare
from assess_collar import faces
from model import maps, shape


class Cross(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        m, rm, ties, s, j, depth = prepare()
        _, cls.nodes, cls.charts = domain.retained(m, rm, 1)
        cls.ties = ties
        cls.c = domain.collar(s, j, depth, False)
        cls.f = domain.collar(s, j, depth, True)

    def test_refined(self):
        rng = np.random.default_rng(998)
        points = []
        for idx, c, h in self.c.parts.values():
            x, _, _ = maps(shape(rng.random((8, 3)), 64), h)
            points.extend(x)
        p = np.array(points)
        groups, t = coupling.locate(self.f, p)
        for key, ids in groups.items():
            x, _, _ = maps(shape(t[ids], 64), self.f.parts[key][2])
            np.testing.assert_allclose(x, p[ids], rtol=0, atol=1e-9)
        void = np.mean([s.points[0] for s in self.f.s.spans], axis=0, dtype=float)
        with self.assertRaises(AssertionError):
            coupling.locate(
                self.f, np.array([[void[0], -float(self.f.depth[0]), void[1]]])
            )

    def test_penalty(self):
        f = self.c
        n = len(self.nodes)
        P, _, area = coupling.penalty(self.ties, self.charts, f, n, 6)
        v = np.vstack(
            [self.nodes[:, :3] / self.nodes[:, 3, None], f.nodes[:, :3]]
        ).ravel()
        self.assertLess(np.linalg.norm(P @ v), 1e-10)
        rigid = np.zeros_like(v)
        rigid[3 * n :: 3] = 1
        self.assertAlmostEqual(rigid @ (P @ rigid), sum(area), places=8)
        self.assertAlmostEqual(
            area[1],
            float((f.s.box[0][1] - f.s.box[0][0]) * (f.depth[1] - f.depth[0])),
            places=8,
        )

    def test_jumps(self):
        f = self.f
        j = faces(f, np.random.default_rng(391).normal(size=(len(f.nodes), 3)) * 1e-4)
        for name in ["radial", "depth", "smooth"]:
            self.assertLess(j[name]["maxima"][0], 1e-7)
        for name in ["tips", "corners"]:
            self.assertGreater(j[name]["maxima"][0], 1e-5)
        for result in j.values():
            self.assertLess(result["maxima"][3], 1e-15)
