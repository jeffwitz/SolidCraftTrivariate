"""Independent checks of the fitted collar geometry, basis and patch solve."""

import copy
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
from sampling import inverse
from fractions import Fraction as F
import random
from types import SimpleNamespace
import unittest
import numpy as np
import scipy.sparse.linalg as sla
from geometry import build
from collar_basis import extraction, rows, smooth
from bands import bands
from collar_replay import fixture
from solve import assemble
from traces import evaluate


def generated():
    rng = random.Random(74152)
    for i in range(50):
        a, b = rng.randint(10, 30), rng.randint(10, 30)
        c = rng.randint(4, 7)
        points = [
            (10 * a, 0),
            (10 * a, -c * b),
            (c * a, -10 * b),
            (0, -10 * b),
            (-c * a, -10 * b),
            (-10 * a, -c * b),
            (-10 * a, 0),
            (-10 * a, c * b),
            (-c * a, 10 * b),
            (0, 10 * b),
            (c * a, 10 * b),
            (10 * a, c * b),
            (10 * a, 0),
        ]
        entities = [
            dict(
                id=str(rng.getrandbits(64)),
                degree=3,
                knots=[0] * 4 + [1] * 4,
                controls=[(x, y, 10) for x, y in points[j : j + 4]],
            )
            for j in range(0, 12, 3)
        ]
        box = (
            (-a - rng.randint(10, 20), a + rng.randint(10, 20)),
            (-b - rng.randint(10, 20), b + rng.randint(10, 20)),
        )
        yield entities, box


def transform(entities, box):
    out = copy.deepcopy(entities)
    for e in out:
        e["controls"] = [
            (7 * w - 3 * y, 3 * x - 13 * w, w) for x, y, w in e["controls"]
        ]
    a, b = box
    return out, ((7 - 3 * b[1], 7 - 3 * b[0]), (3 * a[0] - 13, 3 * a[1] - 13))


def oracle(entities, box):
    # Green's theorem on the original unsplit loop. Three-point Gauss
    # integrates x dy - y dx (degree <=5) exactly in exact arithmetic.
    t, w = np.polynomial.legendre.leggauss(3)
    u = (t + 1) / 2
    area = np.prod([float(b - a) for a, b in box])
    for e in entities:
        c = np.array([[x / z, y / z] for x, y, z in e["controls"]])
        x, y = (
            np.array([(1 - u) ** 3, 3 * u * (1 - u) ** 2, 3 * u * u * (1 - u), u**3])
            .T.dot(c)
            .T
        )
        dx, dy = (
            3
            * np.array([(1 - u) ** 2, 2 * u * (1 - u), u * u])
            .T.dot(np.diff(c, axis=0))
            .T
        )
        area += w @ (x * dy - y * dx) / 4
    return area


def check_volume(parts, expected):
    # Independent tensor Gauss integration of the planar determinant.
    t, w = np.polynomial.legendre.leggauss(3)
    u = (t + 1) / 2
    b = np.array([(1 - u) ** 3, 3 * u * (1 - u) ** 2, 3 * u * u * (1 - u), u**3]).T
    d = 3 * np.array([(1 - u) ** 2, 2 * u * (1 - u), u * u]).T
    area = 0
    for ids, c, h in parts:
        xy = h.reshape(4, 4, 4, 4)[:, :, 0, :2]
        a = np.einsum("ui,vj,ijx->uvx", d, b, np.diff(xy, axis=0))
        r = np.einsum("ui,vj,ijx->uvx", b, d, np.diff(xy, axis=1))
        area += w @ (a[:, :, 0] * r[:, :, 1] - r[:, :, 0] * a[:, :, 1]) @ w / 4
    np.testing.assert_allclose(area, expected, rtol=2e-13)


def check_jets(test, section):
    # Exact first / second differences per global column at shared faces.
    joins = [
        (smooth(section, i), smooth(section, i, True))
        for i in range(len(section.spans))
    ]
    nets = [
        [
            np.array(list(rows(i, layer, joins)), object).reshape(4, 4, 4)
            for layer in (0, 1)
        ]
        for i in range(len(joins))
    ]

    def compare(a, b, order):
        for p, q in zip(a.reshape(4, -1).T, b.reshape(4, -1).T):
            test.assertEqual(p[-1], q[0])
            if not order:
                continue
            for key in set().union(*p, *q):
                x, y, z = [r.get(key, 0) for r in p[1:]]
                a, b = [r.get(key, 0) for r in q[1:3]]
                test.assertEqual(z - y, a - z)
                if order == 2:
                    test.assertEqual(x - 2 * y + z, z - 2 * a + b)

    for i, (inner, outer) in enumerate(nets):
        compare(inner.swapaxes(0, 1), outer.swapaxes(0, 1), 2)
        compare(nets[i - 1][0], inner, joins[i][0])
        compare(nets[i - 1][1], outer, all(joins[i]))


def patch_test(nodes, parts, length, area):
    # Uniform compression, unit traction, exact Poisson displacement on
    # the bottom, all lateral faces free. Same assembler as the failed ladder.
    caps = [[(2, 0, False), (2, 1, True)] for _ in parts]
    charts = [{(0, 0, 0): p} for p in parts]
    K, clamp, f, vol, defect = assemble(
        SimpleNamespace(caps=caps), nodes, parts, 6, charts
    )
    np.testing.assert_allclose([vol, -sum(f)], [length * area, area], rtol=1e-12)
    assert defect < 1e-10
    exact = (nodes[:, :3] - [0, 0, nodes[:, 2].min()]) * [0.33, 0.33, -1] / 70000
    free = np.repeat(~clamp, 3)
    u = exact.ravel().copy()
    u[free] = 0
    u[free] = sla.spsolve(K.tocsr()[free][:, free], (f - K @ u)[free])
    np.testing.assert_allclose(u, exact.ravel(), atol=1e-10, rtol=0)
    for cell in parts:
        for d in (0, 1):
            q = np.full((2, 3), 0.5)
            q[:, d] = [0, 1]
            _, _, stress, _ = evaluate(cell, q, u.reshape(-1, 3))
            np.testing.assert_allclose(
                stress, [np.diag([0.0, 0.0, -1.0])] * 2, atol=1e-7, rtol=0
            )


def check_nonaffine(section, nodes, parts):
    # No projection and no stress averaging: use the same arbitrary nodal
    # displacement on both sides, evaluate both maps independently.
    u = np.random.default_rng(9523).normal(size=(len(nodes), 3)) * 1e-4
    uv = np.array([[a, b] for a in (0.125, 0.5, 0.875) for b in (0.25, 0.75)])

    def face(left, right, d, continuous):
        x, _, s, a = evaluate(left, np.insert(uv, d, 1, axis=1), u)
        y, _, t, b = evaluate(right, np.insert(uv, d, 0, axis=1), u)
        np.testing.assert_allclose(x, y, rtol=0, atol=1e-12)
        np.testing.assert_allclose(a, b, rtol=0, atol=1e-17)
        if continuous:
            np.testing.assert_allclose(s, t, rtol=0, atol=1e-9)
        else:
            # Negative control: the test field exposes the intentionally
            # released derivatives, not a constant-stress patch.
            assert np.max(abs(s - t)) > 1e-6

    for i in range(len(section.spans)):
        face(parts[2 * i], parts[2 * i + 1], 1, True)
        face(parts[2 * i - 2], parts[2 * i], 0, smooth(section, i))
        face(
            parts[2 * i - 1],
            parts[2 * i + 1],
            0,
            smooth(section, i) and smooth(section, i, True),
        )


class TestCollar(unittest.TestCase):
    def test_seeded(self):
        for entities, box in generated():
            # Exercise the band planner with a generated through opening and
            # the same profile in the attached frame.
            stock = (*box, (2 * box[1][0], 2 * box[1][1]))
            plan = bands(
                stock, 0, entities, copy.deepcopy(entities), box[1][1] - box[1][0], 1
            )
            a = plan[0].section
            self.assertLess(plan[0].depth[1], plan[1].depth[0])
            self.assertEqual(
                plan[2].section.box[1], (plan[0].depth[1], plan[1].depth[0])
            )
            b = build(*transform(entities, box), 1)
            for i, strip in enumerate(a.strips):
                self.assertTrue(smooth(a, i))
                for p, q in zip(strip, b.strips[i]):
                    self.assertEqual(tuple((7 - 3 * y, 3 * x - 13) for x, y in p), q)
            nodes, parts = extraction(a, (0, 1))
            for ids, c, h in parts:
                self.assertEqual(np.linalg.matrix_rank(c), 64)
                np.testing.assert_allclose(c @ nodes[ids], h, atol=1e-13)
                self.assertTrue(np.all(c >= 0) and np.all(c.sum(1) == 1))
            check_volume(parts, oracle(entities, box))

    def test_refusals(self):
        e, box = next(generated())
        backup = copy.deepcopy(e)
        cases = [
            (e[:-1], box, {}),
            (e, ((0, 1), (0, 1)), {}),
            (e, box, {"ratio": F(100)}),
            (e, box, {"ratio": 0.1}),
            ([dict(s, controls=s["controls"][::-1]) for s in e[::-1]], box, {}),
        ]
        weighted = copy.deepcopy(e)
        weighted[0]["controls"][1] = (0, 0, 1)
        cases.append((weighted, box, {}))
        double = e + [dict(s, id="copy" + s["id"]) for s in e]
        cases.append((double, box, {}))
        for data, outer, params in cases:
            with self.assertRaises(ValueError):
                build(data, outer, 1, **params)
        self.assertEqual(e, backup)
        stock, _, through, side, depth = fixture()
        with self.assertRaises(ValueError):
            bands(stock, stock[-1][-1], through, side, depth)

    def test_probe_locations(self):
        # Integration only: no stresses, loads or solutions in the builder.
        side = bands(*fixture())[-1]
        _, parts = extraction(side.section, side.depth)
        path = (
            Path(__file__).resolve().parents[3]
            / "docs/results/atlas-global-fem/replay.zip"
        )
        with ZipFile(path) as archive:
            data = archive.read("solidcraft-artifacts/peak-check/probes.npz")
        with np.load(BytesIO(data)) as stations:
            xyz = stations["xyz"]
        x, y, z = xyz.reshape(-1, 3).T
        owners, uv = inverse(SimpleNamespace(cells=parts), np.column_stack([x, z, -y]))
        self.assertTrue(np.all((0 <= uv) & (uv <= 1)))
        self.assertTrue(np.all(owners.reshape(xyz.shape[:-1])[:, 0] % 2 == 0))

    def test_bands(self):
        args = fixture()
        lower, upper, front = bands(*args)
        self.assertEqual(front.section.box[1], (lower.depth[1], upper.depth[0]))
        self.assertLess(
            -front.depth[0], min(F(y, w) for e in args[2] for x, y, w in e["controls"])
        )
        self.assertEqual(front.world((3, 4, 5)), (3, -5, 4))
        for band in (lower, upper, front):
            section = band.section
            entities = args[2 if band.owner == "through" else 3]
            transformed = build(*transform(entities, section.box))
            source = {e["id"]: e["controls"] for e in entities}
            for i, s in enumerate(section.spans):
                self.assertEqual(smooth(section, i), s.lo != 0)
                for row, q in zip(section.strips[i], transformed.strips[i]):
                    self.assertEqual(tuple((7 - 3 * y, 3 * x - 13) for x, y in row), q)
                for t in (F(0), F(1, 3), F(2, 3), F(1)):

                    def point(c, u):
                        return tuple(
                            sum(
                                w * x
                                for w, x in zip(
                                    (
                                        (1 - u) ** 3,
                                        3 * u * (1 - u) ** 2,
                                        3 * u * u * (1 - u),
                                        u**3,
                                    ),
                                    axis,
                                )
                            )
                            for axis in zip(*c)
                        )

                    x, y, w = point(source[s.source], s.lo + (s.hi - s.lo) * t)
                    self.assertEqual(
                        point([p[0] for p in section.strips[i]], t), (x / w, y / w)
                    )
            check_jets(self, section)
            nodes, parts = extraction(section, band.depth)
            for ids, c, h in parts:
                np.testing.assert_allclose(c @ nodes[ids], h, atol=1e-13)
            check_nonaffine(section, nodes, parts)
            patch_test(
                nodes,
                parts,
                float(band.depth[1] - band.depth[0]),
                oracle(entities, section.box),
            )
