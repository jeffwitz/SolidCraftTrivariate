"""Independent polynomial and physical checks for the two-level pilot."""

from fractions import Fraction as F
from itertools import product
import copy
import random
import unittest
import numpy as np
from level_body import body, parse, recipe
from level_trace import layers, certify_intervals, pressure, restriction
from level_sites import probes


class CheckFaces(unittest.TestCase):
    def test_exact_integrals(self):
        for bound in [(F(0), F(31, 9)), (F(1, 9), F(37, 13))]:
            w = pressure([F(0), F(3, 8), F(2), F(4)], bound)
            a, b = bound
            for i in range(3):
                self.assertEqual(
                    sum(f * t**i for t, f in w.items()),
                    (b ** (i + 1) - a ** (i + 1)) / (i + 1),
                )

    def test_reject_incomplete_or_crossed(self):
        base = [F(0), F(1, 2), F(1)]
        for fine in [[0, 1], [0, F(1, 3), 1], [0, 0, F(1, 2), 1], base[:-1], []]:
            with self.assertRaises(ValueError):
                certify_intervals(base, fine)
        with self.assertRaises(ValueError):
            restriction(base, F(-1, 5))

    def test_recipe_refusals(self):
        for k in ("boss", "pocket"):
            for change in (
                dict(corner=[0, 5, 8]),
                dict(length=50),
                dict(height=0),
                dict(corner=[8, 8, 7]),
                dict(operation="intersect"),
            ):
                c = recipe(k)
                c[1]["params"].update(change)
                original = copy.deepcopy(c)
                with self.assertRaises(ValueError):
                    parse(c)
                self.assertEqual(c, original)

    def test_contacts(self):
        for k in ("boss", "pocket"):
            d = parse(recipe(k))
            b = body(d)
            area = 0
            for join in b["interfaces"]:
                a = join["first"]
                if a["axis"] == 2:
                    self.assertTrue(a["upper"])
                    self.assertEqual(a["parent"], "cell0")
                    dx, dy = [F(*r) - F(*s) for s, r in a["domain"]]
                    area += dx * dy * d["L"] * d["D"]
            self.assertEqual(
                area, d["area"] if k == "boss" else d["L"] * d["D"] - d["area"]
            )
            self.assertEqual(probes(k).shape, (36, 3))
            for xyz in probes(k):
                self.assertEqual(
                    sum(
                        all(a < t < b for t, (a, b) in zip(xyz, box))
                        for box in d["boxes"]
                    ),
                    1,
                )

    def test_seeded_fields(self):
        rng = random.Random(24122026)
        for i in range(50):
            k = "pocket" if i % 2 else "boss"
            c = recipe(k)
            x, y = rng.randint(3, 16), rng.randint(3, 10)
            c[1]["params"].update(
                corner=[x, y, 8], length=rng.randint(8, 24), width=rng.randint(7, 16)
            )
            d = parse(c)
            study = layers(d, 2, False)
            p, q, *_ = study["layers"]
            T = study["T"]
            self.assertLessEqual(q.stats["trace_width"], 9)

            # All tensor monomials, including the mixed biquadratic term.
            def modes(a):
                u, v = a.xy.T / [[d["L"]], [d["D"]]]
                return np.stack(
                    [u**a * v**b for a, b in product(range(3), repeat=2)], axis=1
                )

            np.testing.assert_allclose(T @ modes(p), modes(q), atol=1e-13, rtol=0)
            if study["floor"] is not None:
                cx, cy = [(a + b) / 2 for a, b in d["foot"]]
                np.testing.assert_allclose(
                    study["floor"] @ p.xy, d["area"] * np.array([cx, cy]), rtol=1e-12
                )

    def test_aligned_is_identification(self):
        for k in ("boss", "pocket"):
            study = layers(parse(recipe(k)), 4, True)
            self.assertTrue(np.all(np.diff(study["T"].indptr) == 1))
            self.assertTrue(np.all(study["T"].data == 1))
