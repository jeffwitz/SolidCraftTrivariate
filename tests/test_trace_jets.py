"""Regression controls for floating physical jet selection."""

import unittest
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/experiments"))
from trace_kernel import constraints, kernel
from trace_jets import equations
from trace_solve import outliers


class TestJets(unittest.TestCase):
    def test_linear_shear(self):
        rng = np.random.default_rng(12807)
        mesh = np.indices((3, 3, 3)).reshape(3, -1).T / 2
        for seed in range(50):
            scale = rng.uniform(0.25, 10)
            shift = rng.uniform(-10, 10, 3)
            shear = rng.uniform(-0.25, 0.25)
            parents = {}
            cells = []
            for side in [0, 1]:
                xyz = mesh.copy()
                xyz[:, 1] += side * shear * mesh[:, 0]
                xyz[:, 0] += side
                xyz = shift + scale * np.roll(xyz, seed % 3, axis=1)
                ids = np.arange(18 * side, 18 * side + 27)
                # Re-index the neighbour by a quarter turn on its face.
                if side and seed % 2:
                    perm = (
                        np.arange(27)
                        .reshape(3, 3, 3)
                        .transpose(0, 2, 1)[:, :, ::-1]
                        .ravel()
                    )
                    xyz, ids = xyz[perm], ids[perm]
                parents[side] = dict(
                    shape=[3] * 3,
                    degrees=[2] * 3,
                    knots=[[[0, 1]] * 3 + [[1, 1]] * 3] * 3,
                    controls=np.column_stack([xyz, np.ones(27)]).tolist(),
                )
                cells.append(
                    dict(
                        native_parent_id=side,
                        scalar_dofs=ids.tolist(),
                        u_mm=np.zeros((27, 3)),
                        domain=[[0, 1]] * 3,
                        field_weights=[1] * 27,
                    )
                )
            uv = rng.uniform(0.01, 0.99, (64, 2))
            o = dict(swap=True, flip_first=True) if seed % 2 else {}
            ids, m = equations(parents, cells, ((0, 0, 1), (1, 0, 0), o, True), uv)
            a, r = constraints(dict(rows=[m[:36]], ids=np.array([ids])), 45, [0], 1e-9)
            self.assertEqual(r.tolist(), [9])
            p = kernel(a, 1e-9)
            self.assertEqual(p.shape, (45, 36))
            self.assertLess(np.max(abs(m[36:] @ p)), 1e-9)
            coords = np.empty((45, 4))
            for side in [0, 1]:
                coords[cells[side]["scalar_dofs"]] = parents[side]["controls"]
            self.assertLess(np.max(abs(m @ coords)), 1e-10)
            from trace_lift import correction, mismatch

            src = [2, 1] if seed % 2 else [1, 2]
            face = (0, 1, 1, 0, 0, src, [bool(seed % 2), False])
            idx = cells[0]["scalar_dofs"] + cells[1]["scalar_dofs"]
            # Physical affine fields need no correction.
            jet = mismatch(parents, cells, 0, face, uv[:4])
            np.testing.assert_allclose(jet @ coords[idx], 0, atol=2e-12)
            # A unit right derivative of a continuous scalar field
            # must be reproduced at the left endpoint of the neighbour.
            v = np.zeros(54)
            v[27:] = mesh[:, 0]
            x = np.insert(uv[:4], 0, 1.0 - 1.0e-7, axis=1)
            delta, grad = correction(parents, cells, 0, face, x)
            np.testing.assert_allclose(grad[:, :, 0] @ v, 1, atol=1.0e-6)
            np.testing.assert_allclose(delta @ v, -1.0e-7, atol=1.0e-12)
            if seed < 4:
                mid = np.insert(uv[:4], 0, 0.9, axis=1)
                _, grad = correction(parents, cells, 0, face, mid)
                for k, step in enumerate(np.eye(3) * 1e-6):
                    minus, plus = [
                        correction(parents, cells, 0, face, mid + sign * step)[0]
                        for sign in (-1, 1)
                    ]
                    np.testing.assert_allclose(
                        (plus - minus) / 2e-6, grad[:, :, k], atol=2e-7
                    )
                with self.assertRaises(ValueError):
                    correction(parents, cells, 0, face, np.zeros((1, 3)))
            parents[1]["controls"][0][0] += 0.01 * scale
            with self.assertRaises(AssertionError):
                equations(parents, cells, ((0, 0, 1), (1, 0, 0), o, True), uv)

    def test_extension_planner(self):
        from unittest.mock import patch
        from trace_lift import plan
        from native_analysis.traction_jump import measure

        with self.assertRaises(ValueError):
            measure({}, {"face_extensions": {"1": [0]}}, {})
        cells = [dict(rails=[]), dict(rails=[])]
        sol = dict(sampled_cells=cells, verified_base_pairs=[], sampled_extra_pairs=[])
        pair = ((0, 0, 1), (1, 0, 0), dict(swap=True, flip_first=True), True)

        def select(**kwargs):
            return plan(dict(parents=[]), sol, **kwargs)[1]

        with (
            patch("trace_lift.face_pairs", return_value=[pair]),
            patch(
                "trace_lift.geometry", return_value=np.eye(3)[None, :, :]
            ) as geometry,
        ):
            self.assertIn(0, select())
            geometry.return_value = np.diag([100, 1, 1])[None, :, :]
            self.assertFalse(select())
            self.assertIn(0, select(graded=True))
            cells[0]["singular_corners"] = [[0, 0, 0]]
            self.assertEqual(select(graded=True)[1][0][-1], [False, True])
            cells[1]["rails"] = [[[1, 1], [2, 0]]]
            self.assertFalse(select(graded=True))
            self.assertIn(1, select(graded=True, transverse=True))
            cells[1]["rails"] = [[[0, 0], [2, 0]]]
            self.assertFalse(select(graded=True, transverse=True))

    def test_singular_donor_width(self):
        from unittest.mock import patch
        from trace_lift import decay

        cells = [dict(rails=[]), dict(rails=[[[0, 0], [2, 1]]])]
        t = np.array([1e-3, 1e-4, 1e-5])
        with patch(
            "trace_lift.geometry", return_value=np.broadcast_to(np.eye(3), (3, 3, 3))
        ):
            for src in [[1, 2], [2, 1]]:
                for flip in [[False, True], [True, False]]:
                    axis = src.index(2)
                    uv = np.full((3, 2), 0.5)
                    uv[:, axis] = t if flip[axis] else 1 - t
                    a = decay({}, cells, 0, (0, 1, 1, 0, 0, src, flip), uv)
                    # In this orthonormal chart the limit is 2/t^4.
                    np.testing.assert_allclose(a * t**4, 2, rtol=0.003)

    def test_graded_volume_and_strain(self):
        from trace_lift import graded_rule, stiffness

        for faces in [[(0, 0)], [(1, 1)], [(2, 0), (2, 1)], [(1, 0), (0, 1)]]:
            x, w = graded_rule(5, faces)
            self.assertTrue(np.all(w > 0) and np.all((x > 0) & (x < 1)))
            self.assertAlmostEqual(w.sum(), 1)
            np.testing.assert_allclose(w @ (x**2), np.full(3, 1 / 3))
            # Unit physical gradients. E=5 and nu=1/4 give lambda=mu=2.
            k = stiffness(
                np.broadcast_to(np.eye(3), (len(x), 3, 3)),
                w,
                dict(young_mpa=5, poisson=0.25),
            )
            np.testing.assert_allclose(k, k.T, atol=1e-12)
            u = np.eye(3).ravel()
            self.assertAlmostEqual(u @ k @ u, 30)
            rotation = np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 0]]).ravel()
            self.assertAlmostEqual(rotation @ k @ rotation, 0)

    def test_no_outlier(self):
        self.assertFalse(outliers(np.array([1.0, 2.0, 3.0, 5.0]), 1e-9).any())
        with self.assertRaises(ValueError):
            outliers(np.array([1.0, np.inf]), 1e-9)
        self.assertEqual(
            outliers(np.array([1e6, 2.0, 5.0, 1e5]), 1e-9).tolist(),
            [True, False, False, True],
        )

    def test_refined_coverage(self):
        from trace_check import split_coverage

        faces = [
            dict(first=(0, 0, 1), second=(2, 0, 0)),
            dict(first=(1, 0, 1), second=(3, 0, 0)),
            dict(first=(0, 1, 1), second=(1, 1, 0)),
        ]
        selected = {frozenset(x.values()) for x in faces[1:]}
        result = split_coverage(faces, {0: 2, 2: 2}, 4, selected)
        self.assertEqual(
            result,
            dict(original=1, original_matched=0, introduced=1, introduced_matched=1),
        )
        with self.assertRaises(ValueError):
            split_coverage(faces, {0: 3, 2: 2}, 4, selected)

    def test_projected_work(self):
        from trace_solve import projected_solve
        from scipy import sparse

        # Two coupled 3-D springs. The first node is fixed. Impose
        # a linear midpoint and a longitudinal end force.
        def problem():
            return dict(
                blocks=[(np.eye(3) * v).tolist() for v in [2, -2, -2, 4, -2, -2, 2]],
                columns=[0, 1, 0, 1, 2, 1, 2],
                offsets=[0, 2, 5, 7],
                nodal_load_n=[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
            )

        p = sparse.csr_matrix([[0.0], [0.5], [1.0]])
        result, u = projected_solve(problem(), 3, p)
        np.testing.assert_allclose(u, [0, 0, 0, 0.5, 0, 0, 1, 0, 0])
        self.assertAlmostEqual(result["internal_energy_n_mm"], 0.5)
        np.testing.assert_allclose(result["reaction_force_n"], [-1, 0, 0])

    def test_selective_rule(self):
        from trace_solve import choose

        pairs = np.array([[i, 0, 1, i + 1, 0, 0] for i in range(4)])
        jets = dict(pairs=pairs, ratios=np.array([2.0, 3.0, 5.0, 1e6]))
        decisions, base = choose(
            dict(base_pairs=[pairs[0]]), jets, np.array([12, 9, 15, 16]), "auto", 1e-9
        )
        self.assertEqual(base.tolist(), [True, False, False, False])
        self.assertEqual(decisions.tolist(), [True, True, False, True])

    def test_isolated_tail(self):
        from trace_kernel import independent, separated_rank
        from scipy import sparse

        # The two dominant independent rows remain well separated from
        # perturbations even when a pivot cutoff crosses the tail.
        for tol in (1e-10, 1e-9, 1e-8):
            m = sparse.csr_matrix([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 2e-9]])
            selected = independent(m, tol)
            self.assertEqual(selected.shape, (2, 3))
            self.assertEqual(separated_rank(np.array([1.0, 0.1, 0.03]), 3, 1), 3)
