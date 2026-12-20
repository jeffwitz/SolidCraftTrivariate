"""Manufactured joints: two swept cells, an exterior run and the wall side."""

from collections import Counter
from itertools import product
import unittest
import numpy as np
from src.exact.bernstein import Q
from domain import reference
from test_axial import manufactured
from mantle import Transverse, inclusions, shapes
from mantle_score import directional, grade_group
from axial_solve import rule, assemble, surface
from elastic import apply
from maps import LAM, MU


def patch(rng, wedge):
    # Unit section, compressed/expanded in three directions with a shear
    # and optionally a quarter turn in the transverse plane. Independent
    # cube clock changes on neighbouring elements preserve handedness.
    a, b, h = [Q(int(x), 8) for x in rng.integers(4, 17, 3)]
    scale = np.array([Q(int(x), 8) for x in rng.integers(4, 17, 3)])
    shift = rng.integers(-4, 5, 3).tolist()
    shear = Q(int(rng.integers(-4, 5)), 8)
    rot = rng.integers(4)
    records = []
    incidence = Counter()
    sides = []
    for i, (lo, hi) in enumerate([(0, a), (a, a + b), (-h, 0), (0, a), (a, a + b)]):
        plug = i < 2
        tri = plug and wedge
        net = np.full((2, 2, 2, 4), Q(1), object)
        for j, k, w in product(range(2), repeat=3):
            x, z, y = (j, k, 1 - w) if tri else (j, w, k)
            if not plug:
                z -= 1
            point = scale * np.array([x, lo + (hi - lo) * y, z + shear * x], object)
            for _ in range(rot):
                point[0], point[2] = -point[2], point[0]
            net[j, k, w, :3] = point + shift
        if not tri:
            net = net.transpose(*np.roll([0, 1, 2], rng.integers(3)), 3)
            if rng.integers(2):
                net = net[::-1, ::-1]
        ref, faces, *_ = reference(tri)
        pts = [tuple(net[tuple(v)][:3]) for v in ref]
        keys = [tuple(sorted(pts[v] for v in face)) for face in faces]
        sides.append(keys)
        incidence.update(keys)
        records.append((i, net, tri, {}, plug))
    for i, keys in enumerate(sides):
        for s, key in enumerate(keys):
            if incidence[key] == 1:
                is_floor = i == 0 and all(p[1] == shift[1] for p in key)
                records[i][3][s] = "floor" if is_floor else "free"
    volume = float(np.prod(scale) * (h + (a + b) * (Q(3, 2) if wedge else 2)))
    return manufactured(records), volume


def restriction(f, face):
    c, _, p = face
    _, _, val, g, _ = surface(f, c, p, 4)
    a = np.zeros((len(val), f.n, 4))
    a[:, f.cols(c), 0] = val
    a[:, f.cols(c), 1:] = g
    return a


def sample(f):
    blocks = []
    for c in f.body.m.cells:
        pts, _ = rule(c.prism, 5)
        _, _, val, _ = f.evaluate(c, pts)
        block = np.zeros((len(val), f.n))
        block[:, f.cols(c)] = val
        blocks.append(block)
    return np.vstack(blocks)


class TransverseTests(unittest.TestCase):
    def test_seeded_patch(self):
        rng = np.random.default_rng(625704)
        for i in range(50):
            body, volume = patch(rng, bool(i % 2))
            d, e = (Transverse(body, k) for k in "de")
            self.assertEqual(len(d.anchors), 18)
            self.assertEqual(len(d.local), 3)
            matrices = {}
            for f in (d.parent, e.parent, d, e):
                K, _, meta = assemble(f, 5, {})
                matrices[f] = K
                self.assertAlmostEqual(volume, meta["volume"], places=10)
                self.assertLess(meta["affine_max"], 1.0e-10)
                self.assertAlmostEqual(
                    np.vdot(f.xyz, apply(K, f.xyz)) / (volume * (2 * MU + 3 * LAM)),
                    3,
                    places=10,
                )
            for small, z, big in inclusions(d, e):
                u = rng.normal(size=(small.n, 3))
                np.testing.assert_allclose(
                    apply(matrices[small], u),
                    z.T @ apply(matrices[big], z @ u),
                    atol=2.0e-8,
                    rtol=1.0e-10,
                )
            for f in (d, e):
                self.assertEqual(np.linalg.matrix_rank(sample(f)), f.n)
                for tag, (a, b) in zip(body.faces, body.m.internal, strict=True):
                    j = restriction(f, a) - restriction(f, b)
                    self.assertLess(abs(j[:, :, 0]).max(), 1.0e-12)
                    if tag == "axial" and f.smooth:
                        self.assertLess(abs(j).max(), 1.0e-10)
                    if tag == "mantle":
                        self.assertGreater(abs(j[:, :, 1:]).max(), 1.0e-3)

    def test_derivatives_and_zero_jet(self):
        rng = np.random.default_rng(2564)
        for wedge in (False, True):
            b, _ = patch(rng, wedge)
            for c, (cap, spec, *_) in Transverse(b, "e").local.items():
                r, _ = rule(c.prism, 3)
                u, g = shapes(c, cap, spec, r)
                for j, v in enumerate(np.eye(3) * 1.0e-6):
                    d = (
                        shapes(c, cap, spec, r + v)[0] - shapes(c, cap, spec, r - v)[0]
                    ) / 2.0e-6
                    np.testing.assert_allclose(g[:, :, j], d, atol=2.0e-9, rtol=0)
                end = r.copy()
                end[:, cap.axis] = 1 - cap.end
                self.assertTrue(all(not np.any(a) for a in shapes(c, cap, spec, end)))
                self.assertFalse(np.any(shapes(c, cap, spec, reference(c.prism)[2])[0]))

    def test_atomic_refusal(self):
        b, _ = patch(np.random.default_rng(70177), True)
        c = b.m.cells[2]
        for reason in ("top", "inactive", "missing"):
            c.tags.update({0: "top" if reason == "top" else "free"})
            c.affected = reason != "inactive"
            if reason == "missing":
                b.faces = ["remaining" if k == "mantle" else k for k in b.faces]
            before = [
                (dict(k.tags), k.affected, k.ids.tobytes(), k.net.tolist())
                for k in b.m.cells
            ]
            with self.assertRaises(ValueError):
                Transverse(b, "e")
            self.assertEqual(
                before,
                [
                    (dict(k.tags), k.affected, k.ids.tobytes(), k.net.tolist())
                    for k in b.m.cells
                ],
            )

    def test_two_references(self):
        def pair(x, y):
            return {"N0": {"tensor": x}, "N1": {"tensor": y}}

        parent = pair(0.14, 0.14)
        self.assertFalse(directional(pair(0.13, 0.09), parent, 0.02)["separated"])
        self.assertFalse(directional(pair(0.04, 0.04), parent, 0.051)["lower"])
        self.assertTrue(directional(pair(0.09, 0.09), parent, 0.02)["separated"])
        rows = {
            k + f: dict(
                Ngate="pass",
                Lgate="pass",
                L5={"tensor": 0.06, "vm": 0.06},
                N1={"tensor": 0.06, "vm": 0.06},
                N0={"tensor": 0.06},
            )
            for k in "HA"
            for f in "csde"
        }
        rows["He"]["N1"]["vm"] = 0.081
        grade_group(
            dict(results=rows, spread={"N": {"tensor": 0.02}, "L": {"tensor": 0.08}})
        )
        self.assertEqual(rows["He"]["Njoint"], "fail")
        self.assertEqual(rows["He"]["Ljoint"], "unresolved")
