"""Polynomial reproduction, conformity and independent volume/equilibrium checks."""

from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
from itertools import product
import json
import numpy as np
import unittest

import physical_indicator as diagnostic
from physical_thb import evaluator, solve
from physical_thb_space import leaves, transform


def part(seed, move=False, notch=True):
    rng = np.random.default_rng(seed)
    size = rng.uniform(0.85, 1.15, 3)
    origin = np.zeros(3)
    axes = np.eye(3)
    if move:
        size *= 2.0
        axes = np.roll(np.eye(3), 1 + seed % 2, axis=0)
        origin = rng.uniform(-4, 4, 3)
    alpha = np.random.default_rng(seed + 100).uniform(0.13, 0.31) if notch else 0
    controls = []
    for i, j, k in product(range(2), range(2), range(3)):
        u = [i + (1 - i) * (k == 1) * alpha, j, 0.5 * k]
        controls.append([*(origin + axes @ (size * u)), 1.0])

    def knots(d):
        return [[0, 1]] * (d + 1) + [[1, 1]] * (d + 1)

    parent = dict(
        id=str(rng.integers(10**8)),
        shape=[2, 2, 3],
        degrees=[1, 1, 2],
        controls=controls,
        knots=[knots(d) for d in (1, 1, 2)],
    )
    b = [
        dict(
            feature=str(rng.integers(10**8)),
            region=dict(
                parent=parent["id"], axis=i, upper=bool(j), domain=[knots(0)] * 2
            ),
        )
        for i, j in product(range(3), range(2))
    ]
    body = dict(parents=[parent], boundary_regions=b, interfaces=[])
    job = dict(
        material=dict(
            young_mpa=np.random.default_rng(seed + 200).uniform(1000, 1.0e5),
            poisson=0.28,
        ),
        order=6,
        formulation="displacement",
        plan=dict(steps=[]),
        loads=[
            dict(
                select=dict(feature=b[5]["feature"]), vector_mpa=(-axes[:, 2]).tolist()
            )
        ],
        supports=[dict(select=dict(feature=b[4]["feature"]), components=[0, 1, 2])],
    )
    cells = [dict(native_parent_id=parent["id"], domain=[[0, 1]] * 3)]
    return body, cells, job, origin, axes, size, alpha


class PhysicalTHB(unittest.TestCase):
    def test_swept_solves(self):
        for seed in range(50):
            energies = []
            for move in [False, True]:
                with self.subTest(seed=seed, move=move), redirect_stdout(StringIO()):
                    body, cells, job, origin, axes, size, a = part(seed, move)
                    old = deepcopy((body, cells, job))
                    sol = solve(body, cells, job, 3, 6, 1, diagnostics=diagnostic)
                    eta = sol["equilibrium_indicator"]["indicator"]
                    self.assertGreater(eta, 0)
                    self.assertAlmostEqual(np.linalg.norm(sol["equilibrium_leaf"]), eta)
                    self.assertEqual(len(sol["equilibrium_leaf"]), sol["thb_leaf_count"])
                    diagnostic.sampler(sol)
                    self.assertEqual(old, (body, cells, job))
                    self.assertAlmostEqual(
                        sol["volume_mm3"] / np.prod(size), 1 - a / 3, places=10
                    )
                    self.assertAlmostEqual(
                        sol["area_mm2"] / np.prod(size[:2]), 1.0, places=10
                    )
                    np.testing.assert_allclose(
                        sol["reaction_force_n"],
                        np.prod(size[:2]) * axes[:, 2],
                        atol=1.0e-9,
                    )
                    self.assertLess(sol["relative_residual"], 1.0e-8)
                    energies.append(sol["strain_energy_n_mm"] / np.prod(size))
                    ev = evaluator(json.loads(json.dumps(sol)))
                    u, _ = ev(
                        origin
                        + np.array([[0.15, 0.2, 0], [0.5, 0.9, 0]]) * size @ axes.T,
                        job["material"],
                    )
                    np.testing.assert_allclose(u, 0, atol=1.0e-12)
            np.testing.assert_allclose(*energies, rtol=1.0e-8)

    def test_transverse_traction_rows_include_axial_index(self):
        frame = dict(n=np.array([3, 2, 2]), origin=np.zeros(3), axes=np.eye(3), h=np.ones(3))
        fine = np.zeros((4, 4), dtype=bool)
        fine[2:, :2] = True
        lay = leaves(frame, [np.ones((2, 2), dtype=bool), fine])
        xyz = np.vstack([(lay["rows"][0] + .5),
                         (lay["rows"][1] + .5) / [1, 2, 2]])
        rows, h = diagnostic.leaf_rows(frame, lay, xyz)
        np.testing.assert_array_equal(rows, np.arange(21))
        np.testing.assert_array_equal(h, [1.] * 9 + [.5] * 12)

    def test_multilevel_exact_affine_and_c1(self):
        rng = np.random.default_rng(88232)
        mat = dict(young_mpa=1.0, poisson=0.0)
        frame = dict(
            n=np.array([3, 8, 7]), h=np.ones(3), axes=np.eye(3), origin=np.zeros(3)
        )
        masks = [np.ones((8, 7), bool)]
        marks = []
        for i in [1, 2, 3]:
            a = np.zeros_like(masks[-1])
            k = 4 * 2 ** (i - 1)
            a[k - 2 : k + 2, k - 2 : k + 2] = True
            marks.append(np.flatnonzero(a).tolist())
            masks.append(a.repeat(2, 0).repeat(2, 1))
        maps, sites = transform(frame, masks, leaves(frame, masks))
        self.assertTrue(all(op.data.min() >= 0 for op, _ in maps if op.nnz))
        data = dict(frame=frame, coefficients=sites, thb=marks)
        x = rng.random((200, 3)) * frame["n"]
        u, s = evaluator(data)(x, mat)
        np.testing.assert_allclose(u, x, atol=2.0e-13)
        np.testing.assert_allclose(s, np.tile(np.eye(3), (len(x), 1, 1)), atol=2.0e-13)
        data["coefficients"] = rng.normal(size=sites.shape)
        ev = evaluator(data)
        for t in (2.0, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0):
            a = np.column_stack(
                (rng.uniform(0, 3, 30), np.full(30, t), rng.uniform(3.5, 4.5, 30))
            )
            for points in [a, a[:, [0, 2, 1]]]:
                axis = 1 if points is a else 2
                eps = np.eye(3)[axis] * 1.0e-11
                for left, r in zip(ev(points - eps, mat), ev(points + eps, mat)):
                    np.testing.assert_allclose(left, r, atol=3.0e-8, rtol=0)

    def test_refusals(self):
        body, cells, job, *_ = part(99, notch=False)
        old = deepcopy(body)
        for levels, reason in [
            (0, "one to six"),
            (7, "one to six"),
            (2, "curved swept"),
        ]:
            with self.assertRaisesRegex(ValueError, reason):
                solve(body, cells, job, 4, 6, levels)
        self.assertEqual(body, old)
        with self.assertRaisesRegex(ValueError, "non-nested"):
            evaluator(dict(frame=dict(n=[3, 3, 3]), thb=[[0], [35]]))
