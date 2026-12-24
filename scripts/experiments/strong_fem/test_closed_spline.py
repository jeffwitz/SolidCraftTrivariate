"""Independent periodic B-spline, refusal, and between-node checks."""

import unittest
from copy import deepcopy
import numpy as np
from scipy.interpolate import BSpline
from cross_body import assemble
from cross_trace import check_map, layers
from shoulder import evaluate
from spline_cases import commands, probes
from spline_geometry import parse, sections
from trace import Plane, basis1


class ClosedSpline(unittest.TestCase):
    def test_seeded_cubics(self):
        rng = np.random.default_rng(20261224)
        for i in range(50):
            cut = commands("rim-convex-inside")
            # Vary control count, seam, scale, planar orientation and placement.
            count = 8 if i % 2 else 12
            theta = np.arange(count) * 2 * np.pi / count
            scale = int(rng.integers(10, 30))
            for cmd in cut[:2]:
                p = cmd["params"]
                p["corner"] = [v * scale for v in p["corner"]]
                for key in ("length", "width", "height"):
                    p[key] *= scale
            cut[-1]["params"]["distance"] *= scale
            pts = np.rint(
                np.stack([6 * np.cos(theta), 5 * np.sin(theta)], 1) * scale
            ).astype(int)
            pts += rng.integers(-2, 3, size=pts.shape)
            for _ in range(i % 4):
                pts = pts[:, ::-1] * [1, -1]
            pts = (
                np.roll(pts, i, axis=0)
                + [24 * scale, 16 * scale]
                + rng.integers(-3, 4, 2)
            )
            cut[3]["params"]["points"] = pts.tolist()
            d = parse(cut)
            body = assemble(d, sections)
            self.assertEqual(len(body["parents"]), 3 * count + 4)
            # Direct de Boor evaluation with uniform knots, independent of extraction.
            coeff = np.vstack((pts[-1], pts, pts[:2]))
            ref = BSpline(np.arange(len(coeff) + 4), coeff, 3)
            t = np.linspace(0, 1, 7)
            for j, arc in enumerate(d["arcs"]):
                xy = basis1(3, t) @ np.array(arc, float)[:, :2]
                np.testing.assert_allclose(xy, ref(3 + j + t), atol=1e-10, rtol=0)

    def test_refusals(self):
        for edit in [
            dict(periodic=False),
            dict(degree=2),
            dict(construction=True),
            dict(points=[[24, 15], [24, 18], [24, 12], [23, 14]]),
        ]:
            hist = deepcopy(commands("rim-convex-inside"))
            hist[3]["params"].update(edit)
            original = deepcopy(hist)
            with self.assertRaises(ValueError):
                parse(hist)
            self.assertEqual(hist, original)
        hist = deepcopy(commands("rim-convex-cross"))
        hist[3]["params"]["points"][2][0] += 1
        with self.assertRaisesRegex(ValueError, "intersection"):
            parse(hist)

    def test_cubic_invisible_to_quadratic_nodes(self):
        d = parse(commands("rim-convex-cross"))
        low, high, links = sections(d)
        i, j, stop = links[0]
        with self.assertRaises(ValueError):
            Plane(low, 1)
        bad = deepcopy(high[j])
        # Perturb by a cubic vanishing at both ends and the midpoint.
        bad["net"][1][0] += 1
        bad["net"][2][0] -= 1
        with self.assertRaisesRegex(ValueError, "incompatible"):
            check_map(low[i], bad, stop)

    def test_random_trace(self):
        rng = np.random.default_rng(2031)
        for k in ("rim-ellipse-inside", "rim-convex-cross"):
            d = parse(commands(k))
            study = layers(d, 2, False, sections, 3)
            p, q, *_ = study["layers"]
            master = rng.normal(size=len(p.free))
            slave = study["T"] @ master
            self.assertGreater(q.stats["interpolated"], 0)
            self.assertEqual(p.stats["elements"], 4 * len(p.tiles))

            def value(plane, values, point):
                raw = np.tile(plane.P @ values, (1, 3, 1))
                return evaluate(
                    plane, np.array([0.0, 1.0]), raw, np.array([*point, 0.37])
                )[0][0]

            for x, y, z in probes(k):
                if z > d["H"]:
                    self.assertAlmostEqual(
                        value(p, master, (x, y)), value(q, slave, (x, y)), places=10
                    )
