"""Independent polynomial cross-section, analytic load and volume oracles."""

import copy
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
import os
import unittest
import numpy as np
import physical_thb as mech
from atlas_thb.domain import Atlas, nodal
from atlas_thb.solve import solve
from affine_space import basis


def generated(rng, holes, scale=1, bend=True):
    # Braced rails enclosing a variable number of lens-sided through slots.
    height = int(rng.integers(10, 18))
    width = int(rng.integers(3, 10))
    run = 0
    removed = 0
    ids = {}
    cells = {}
    links = []
    previous = {}
    for i in range(2 * holes + 1):
        slot = i % 2
        length = int(rng.integers(3, 7) if slot else rng.integers(2, 5))
        sag = F(int(rng.integers(3, 7)), 3) if slot and bend else 0
        here = {}
        for band in range(3):
            if slot and band == 1:
                continue
            tag = int(rng.integers(1000000000))
            here[band] = tag
            if band in previous:
                links.append((previous[band], tag, 0))
            if band - 1 in here:
                links.append((here[band - 1], tag, 1))
            rows = []
            for a, b, c in np.ndindex(4, 4, 4):
                delta = sag if a in (1, 2) else 0
                z = [0, 3 - delta, height - 3 + delta, height]
                pos = (
                    run + F(a * length, 3),
                    width - F(c * width, 3),
                    z[band] + F(b, 3) * (z[band + 1] - z[band]),
                )
                rows.append({ids.setdefault(pos, len(ids)): F(1)})
            cells[tag] = rows
        if slot:
            removed += length * (height - 6 + sag)
        run += length
        previous = here
    points = {j: (*(F(v) * scale for v in xyz), F(1)) for xyz, j in ids.items()}
    return (
        (points, cells, links),
        float((height * run - removed) * width * scale**3),
        float(width * run * scale**2),
    )


def job(t):
    return dict(
        formulation="displacement",
        material=dict(young_mpa=38000.0, poisson=0.26),
        loads=[dict(select=dict(feature="end"), vector_mpa=t)],
        supports=[dict(select=dict(feature="start"), components=[0, 1, 2])],
        order=5,
        plan=dict(steps=[]),
    )


def run(model, t, **kwargs):
    with redirect_stdout(StringIO()):
        return solve(model, job(t), count=5, depth=1, budget=15000, q=4, **kwargs)


class AtlasTests(unittest.TestCase):
    def test_seeded(self):
        rng = np.random.default_rng(180612)
        for k in range(50 if os.getenv("SCT_MIXED_T3") == "1" else 3):
            args, vol, area = generated(rng, 1 + k % 3)
            saved = copy.deepcopy(args)
            a = Atlas(*args)
            t = rng.normal(size=3)
            base = run(a, t)
            self.assertEqual(args, saved)
            self.assertAlmostEqual(base["volume_mm3"] / vol, 1, places=10)
            self.assertAlmostEqual(base["area_mm2"] / area, 1, places=10)
            np.testing.assert_allclose(
                base["reaction_force_n"], -area * t, rtol=1e-7, atol=1e-8
            )
            R = np.roll(np.eye(3), k % 3, axis=0)
            if k % 2:
                R = R @ np.array([[0.6, -0.8, 0], [0.8, 0.6, 0], [0, 0, 1]])
            shift = rng.normal(size=3)
            s = F(1, 4) if k % 2 else F(4)
            p = {i: (x * s, y * s, z * s, w) for i, (x, y, z, w) in args[0].items()}
            other = run(Atlas(p, *args[1:]), R @ t, origin=shift, axes=R)
            self.assertEqual(base["thb"], other["thb"])
            self.assertAlmostEqual(
                other["strain_energy_n_mm"] / base["strain_energy_n_mm"] / float(s**3),
                1,
                places=7,
            )
            self.assertLess(other["relative_residual"], 1e-8)
            probes = rng.uniform(0.05, 0.95, (12, 3)) * a.size
            mat = job(t)["material"]
            u, v = mech.evaluator(base)(probes, mat)
            w, y = mech.evaluator(other)(probes @ R.T * float(s) + shift, mat)
            np.testing.assert_allclose(w, u @ R.T * float(s), atol=1e-9)
            np.testing.assert_allclose(y, R @ v @ R.T, rtol=1e-6, atol=1e-7)

    def test_rational_depth(self):
        # Projective depth substitution r*t/(1-t+r*t), constant physical
        # domain. Each homogeneous control plane k gets a factor r**k.
        rng = np.random.default_rng(116032)
        for holes, r in enumerate([F(2, 3), F(5, 4), F(7, 5)], 1):
            (points, rows, links), volume, area = generated(rng, holes)
            transformed = {}
            for rs in rows.values():
                for k, row in enumerate(rs):
                    i = next(iter(row))
                    transformed[i] = tuple(x * r ** (k % 4) for x in points[i])
            a = Atlas(transformed, rows, links)
            self.assertEqual(
                a.hierarchy(5, 1, 15000)[1],
                Atlas(points, rows, links).hierarchy(5, 1, 15000)[1],
            )
            traction = rng.normal(size=3)
            with redirect_stdout(StringIO()):
                sol = solve(a, job(traction), count=5, depth=1, budget=15000, q=8)
            self.assertAlmostEqual(sol["volume_mm3"] / volume, 1, places=10)
            self.assertAlmostEqual(sol["area_mm2"] / area, 1, places=10)
            np.testing.assert_allclose(
                sol["reaction_force_n"], -area * traction, rtol=1e-7, atol=1e-8
            )

    def test_refusals(self):
        rng = np.random.default_rng(903)
        args, *_ = generated(rng, 1)
        for bad in (args[2][1:], args[2] + args[2][:1]):
            with self.assertRaisesRegex(ValueError, "ledger"):
                Atlas(*args[:2], bad)
        a = Atlas(*args)
        prev = copy.deepcopy(a.nets)
        with self.assertRaises(ValueError):
            a.hierarchy(6, 1, 1)
        with self.assertRaises(ValueError):
            run(a, [1, 0, 0], axes=-np.eye(3))
        with self.assertRaises(ValueError):
            run(a, [0, 0, 0])
        for i, k in prev.items():
            np.testing.assert_array_equal(k, a.nets[i])
        with self.assertRaisesRegex(ValueError, "concave"):
            Atlas(*generated(rng, 1, bend=False)[0]).hierarchy(8, 2, 20000)
        pts, rows, adj = copy.deepcopy(args)
        pts[0] = (0, 0, 0, -1)
        with self.assertRaisesRegex(ValueError, "weight"):
            Atlas(pts, rows, adj)
        rows[next(iter(rows))][0] = {0: F(1, 2)}
        with self.assertRaisesRegex(ValueError, "row"):
            Atlas(args[0], rows, adj)

    def test_prism(self):
        h = np.array(
            [
                (i / 3, j / 3, k / 3, 1)
                for i in range(4)
                for j in range(i + 1)
                for k in range(4)
            ]
        )
        x = np.random.default_rng(105).random((50, 3))
        y = basis(nodal(h), x, positions_only=True)
        np.testing.assert_allclose(
            y,
            x * np.column_stack((np.ones(len(x)), x[:, 0], np.ones(len(x)))),
            atol=1e-13,
        )
