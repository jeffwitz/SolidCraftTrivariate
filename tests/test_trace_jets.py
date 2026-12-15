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
            parents[1]["controls"][0][0] += 0.01 * scale
            with self.assertRaises(AssertionError):
                equations(parents, cells, ((0, 0, 1), (1, 0, 0), o, True), uv)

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
