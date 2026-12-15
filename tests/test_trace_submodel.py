"""Analytic controls for the optional local brick experiment."""

import importlib.util
import sys
import unittest
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/experiments"))


@unittest.skipUnless(importlib.util.find_spec("skfem"), "requires scikit-fem")
class Submodel(unittest.TestCase):
    def test_patch(self):
        from trace_submodel import Box

        rng = np.random.default_rng(12808)
        mat = dict(young_mpa=12000.0, poisson=0.3)
        box = Box(3, mat)
        for i in range(50):
            frame = np.roll(np.eye(3), i % 3, axis=0)
            center = rng.uniform(-10, 10, 3)
            r = rng.uniform(0.25, 10.0)
            stress = rng.normal(size=(3, 3))
            stress += stress.T
            strain = (
                (1 + mat["poisson"]) * stress
                - mat["poisson"] * np.trace(stress) * np.eye(3)
            ) / mat["young_mpa"]
            w = rng.normal(size=(3, 3)) * 1e-4

            def u(x):
                return (x - center) @ (strain + w - w.T)

            out = box.solve(
                center, frame, r, u, stress @ frame[:, 2], [0, 0.1 * r, 0.9 * r]
            )
            for s in out:
                np.testing.assert_allclose(s, stress, rtol=0, atol=1e-10)

    def test_invalid(self):
        from trace_submodel import Box, Transfer

        box = Box(1, dict(young_mpa=12000.0, poisson=0.3))
        for r in [-1, 0, 1]:
            with self.assertRaises(ValueError):
                box.solve(
                    np.zeros(3), np.eye(3), r, lambda x: x * np.nan, np.ones(3), [0]
                )
        field = Transfer.__new__(Transfer)
        field.candidates = []
        with self.assertRaisesRegex(ValueError, "unlocated"):
            field(np.zeros((1, 3)))


class LoadCheck(unittest.TestCase):
    def test_constant_stress(self):
        import json
        from itertools import product
        from tempfile import TemporaryDirectory
        from trace_load_check import audit

        rng = np.random.default_rng(12809)
        x = np.array(list(product([0.0, 0.5, 1.0], repeat=3)))
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            for i in range(50):
                length = rng.uniform(0.25, 10)
                pts = np.roll(x, i % 3, axis=1) * length + rng.uniform(-10, 10, 3)
                p = dict(
                    id="p",
                    shape=[3] * 3,
                    degrees=[2] * 3,
                    knots=[[[0, 1]] * 3 + [[1, 1]] * 3] * 3,
                    controls=np.column_stack([pts, np.ones(27)]).tolist(),
                )
                t = i % 2
                reg = dict(
                    parent="p", axis=(2 - i) % 3, upper=t, domain=[[[0, 1], [1, 1]]] * 2
                )
                b = dict(
                    parents=[p], boundary_regions=[dict(feature="load", region=reg)]
                )
                c = dict(
                    native_parent_id="p",
                    domain=[[0, 1]] * 3,
                    u_mm=(pts * [0.3, 0.3, -1] / 1000).tolist(),
                )
                job = dict(
                    material=dict(young_mpa=1000, poisson=0.3),
                    loads=[
                        dict(select=dict(feature="load"), vector_mpa=[0, 0, 1 - 2 * t])
                    ],
                )
                for name, data in [
                    ("feature", dict(body=b)),
                    ("job", job),
                    ("solution", dict(sampled_cells=[c])),
                ]:
                    (d / (name + ".json")).write_text(json.dumps(data))
                report = audit(d, "solution", 4)
                self.assertAlmostEqual(report["area"], length**2)
                self.assertLess(report["worst"]["mpa"], 1e-10)
            b["boundary_regions"] *= 2
            (d / "feature.json").write_text(json.dumps(dict(body=b)))
            with self.assertRaises(ValueError):
                audit(d, "solution", 4)
