"""Synthetic analytic gates for the independent SciPy elasticity oracle."""

from __future__ import annotations

import itertools
import json
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(Path(__file__).resolve().parent))

import scipy_oracle as oracle  # noqa: E402


def affine_box_controls(x0: float, x1: float) -> list[list[float]]:
    """Homogeneous Q2 controls for an exact affine map with varying weights."""
    wu = np.array([1.0, 1.2, 1.4])
    wv = np.array([1.0, 1.1, 1.2])
    ww = np.array([1.0, 1.3, 1.6])
    nu = np.array([x0 * wu[0], x0 * wu[1] + (x1 - x0) * wu[0] / 2.0,
                   x1 * wu[2]])
    nv = np.array([0.0, wv[0] / 2.0, wv[2]])
    nw = np.array([0.0, ww[0] / 2.0, ww[2]])
    controls = []
    for i, j, k in itertools.product(range(3), repeat=3):
        weight = wu[i] * wv[j] * ww[k]
        controls.append([
            nu[i] * wv[j] * ww[k],
            wu[i] * nv[j] * ww[k],
            wu[i] * wv[j] * nw[k],
            weight,
        ])
    return controls


def face_node(axis: int, upper: bool, a: int, b: int) -> int:
    free = [coordinate for coordinate in range(3) if coordinate != axis]
    q = [0, 0, 0]
    q[axis] = 2 if upper else 0
    q[free[0]], q[free[1]] = a, b
    return (q[0] * 3 + q[1]) * 3 + q[2]


def make_manifest(boxes: list[tuple[str, float, float]]) -> dict:
    cells = [
        {"id": name, "controls_homogeneous": affine_box_controls(x0, x1)}
        for name, x0, x1 in boxes
    ]
    cells.sort(key=lambda cell: cell["id"])
    local_index = {cell["id"]: index for index, cell in enumerate(cells)}
    parent = list(range(27 * len(cells)))

    def find(item: int) -> int:
        if parent[item] != item:
            parent[item] = find(parent[item])
        return parent[item]

    def union(first: int, second: int) -> None:
        a, b = find(first), find(second)
        if a != b:
            parent[max(a, b)] = min(a, b)

    c0_faces = []
    for left, right in zip(cells, cells[1:]):
        left_base = local_index[left["id"]] * 27
        right_base = local_index[right["id"]] * 27
        pairs = []
        for a, b in itertools.product(range(3), repeat=2):
            local_left, local_right = face_node(0, True, a, b), face_node(0, False, a, b)
            pairs.append([local_left, local_right])
            union(left_base + local_left, right_base + local_right)
        c0_faces.append({
            "first": {"patch": left["id"], "side": "u1"},
            "second": {"patch": right["id"], "side": "u0"},
            "orientation": {"flip_first": False, "flip_second": False, "swap": False},
            "local_node_pairs": pairs,
        })

    representatives: dict[int, tuple[str, int]] = {}
    for cell_index, cell in enumerate(cells):
        for local in range(27):
            root = find(cell_index * 27 + local)
            key = (cell["id"], local)
            representatives[root] = min(representatives.get(root, key), key)
    ordered = sorted(representatives, key=lambda root: representatives[root])
    canonical = {root: index for index, root in enumerate(ordered)}
    mappings = []
    for cell_index, cell in enumerate(cells):
        mapping = [canonical[find(cell_index * 27 + local)] for local in range(27)]
        cell["scalar_dofs"] = mapping
        mappings.append(mapping)
    ndof = len(ordered)
    gismo_map = {
        "implementation": "gismo_expected",
        "scalar_ndof": ndof,
        "patch_order": [cell["id"] for cell in cells],
        "local_to_global_scalar": mappings,
        "vector_rule": "canonical_vector_id=3*canonical_scalar_id+component_xyz",
    }
    rust_map = dict(gismo_map, implementation="rust")
    external_faces = []
    for cell in cells:
        for side in ("u0", "u1", "v0", "v1", "w0", "w1"):
            if (cell["id"] == "patch_a" and side == "u1") or (cell["id"] == "patch_b" and side == "u0"):
                continue
            external_faces.append({"patch": cell["id"], "side": side})
    return {
        "schema": "synthetic_rational_q2_test_manifest_v1",
        "space": {"cell_count": len(cells), "scalar_ndof": ndof, "vector_ndof": 3 * ndof},
        "cells": cells,
        "c0_faces": c0_faces,
        "implementation_maps": {"rust": rust_map, "gismo_expected": gismo_map},
        "external_faces": external_faces,
    }


def affine_coefficients(manifest: dict, gradient: np.ndarray, offset: np.ndarray) -> np.ndarray:
    ndof = manifest["space"]["scalar_ndof"]
    result = np.zeros(3 * ndof)
    assigned = np.zeros(ndof, dtype=bool)
    patch_map = oracle._map_by_patch(manifest)
    for cell in manifest["cells"]:
        homogeneous = np.asarray(cell["controls_homogeneous"], dtype=float)
        points = homogeneous[:, :3] / homogeneous[:, 3, None]
        values = points @ gradient.T + offset
        for local, scalar in enumerate(patch_map[cell["id"]]):
            if assigned[scalar]:
                np.testing.assert_allclose(result[3 * scalar:3 * scalar + 3], values[local], atol=2e-14, rtol=2e-14)
            else:
                result[3 * scalar:3 * scalar + 3] = values[local]
                assigned[scalar] = True
    if not np.all(assigned):
        raise AssertionError("synthetic canonical map has an unassigned scalar DOF")
    return result


class ScipyOracleTests(unittest.TestCase):
    def test_locked_environment_and_rational_q2_basis(self) -> None:
        versions = oracle.verify_environment()
        self.assertEqual(versions, {"python": "3.12.3", "numpy": "2.4.4", "scipy": "1.17.1"})
        controls = np.asarray(affine_box_controls(-2.0, 3.0))
        for uvw in ((0.17, 0.63, 0.29), (0.5, 0.5, 0.5), (0.91, 0.08, 0.72)):
            basis, derivative, point, jacobian, det_j = oracle.rational_q2_basis(controls, uvw)
            np.testing.assert_allclose(np.sum(basis), 1.0, atol=2e-15, rtol=0.0)
            np.testing.assert_allclose(np.sum(derivative, axis=0), np.zeros(3), atol=3e-15, rtol=0.0)
            np.testing.assert_allclose(point, [-2.0 + 5.0 * uvw[0], uvw[1], uvw[2]], atol=2e-14, rtol=2e-14)
            np.testing.assert_allclose(jacobian, np.diag([5.0, 1.0, 1.0]), atol=2e-14, rtol=2e-14)
            self.assertGreater(det_j, 0.0)
            epsilon = 1e-6
            for axis in range(3):
                plus, minus = list(uvw), list(uvw)
                plus[axis] += epsilon
                minus[axis] -= epsilon
                numerical = (
                    oracle.rational_q2_basis(controls, plus)[0]
                    - oracle.rational_q2_basis(controls, minus)[0]
                ) / (2 * epsilon)
                np.testing.assert_allclose(derivative[:, axis], numerical, atol=2e-9, rtol=2e-9)

    def _assert_affine_patch(self, manifest: dict, volume: float) -> None:
        young, poisson, order = 210000.0, 0.3, 16
        gradient = np.array([[0.001, 0.002, -0.001], [0.002, -0.001, 0.003], [-0.001, 0.003, 0.002]])
        offset = np.array([0.2, -0.3, 0.5])
        stiffness = oracle.assemble_stiffness(manifest, young, poisson, order)
        fixed = oracle.fixed_vector_dofs(manifest, manifest["external_faces"])
        exact = affine_coefficients(manifest, gradient, offset)
        solution = oracle.solve_reduced_system(stiffness, np.zeros_like(exact), fixed, exact[fixed])
        symmetry = np.linalg.norm((stiffness - stiffness.T).data) / max(np.linalg.norm(stiffness.data), 1.0)
        self.assertLess(symmetry, 2e-13)
        relative_error = np.linalg.norm(solution.displacement - exact) / np.linalg.norm(exact)
        self.assertLess(relative_error, 2e-11)
        self.assertLess(solution.residual_ratio, 2e-12)

        strain = 0.5 * (gradient + gradient.T)
        shear = young / (2.0 * (1.0 + poisson))
        lame = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
        stress = lame * np.trace(strain) * np.eye(3) + 2.0 * shear * strain
        expected_energy = 0.5 * float(np.sum(stress * strain)) * volume
        self.assertGreater(solution.strain_energy, 0.0)
        self.assertLess(abs(solution.strain_energy - expected_energy) / expected_energy, 2e-11)

        internal = np.asarray(stiffness @ solution.displacement).reshape(-1, 3)
        free_residual = np.linalg.norm((stiffness @ solution.displacement)[solution.free_dofs])
        self.assertLess(free_residual / max(np.linalg.norm(stiffness @ solution.displacement), 1.0), 2e-12)
        self.assertLess(np.linalg.norm(np.sum(internal, axis=0)) / max(np.linalg.norm(internal), 1.0), 2e-12)
        coordinates = np.zeros((manifest["space"]["scalar_ndof"], 3))
        seen = np.zeros(manifest["space"]["scalar_ndof"], dtype=bool)
        for cell in manifest["cells"]:
            controls = np.asarray(cell["controls_homogeneous"], dtype=float)
            points = controls[:, :3] / controls[:, 3, None]
            for local, scalar in enumerate(oracle._map_by_patch(manifest)[cell["id"]]):
                coordinates[scalar] = points[local]
                seen[scalar] = True
        self.assertTrue(np.all(seen))
        reaction_moment = np.sum(np.cross(coordinates, internal), axis=0)
        self.assertLess(np.linalg.norm(reaction_moment) / max(np.linalg.norm(internal), 1.0), 3e-12)

    def test_single_affine_patch_energy_residual_and_equilibrium(self) -> None:
        manifest = make_manifest([("patch", 0.0, 1.0)])
        self._assert_affine_patch(manifest, volume=1.0)

    def test_two_patch_c0_affine_energy_and_trace_gate(self) -> None:
        manifest = make_manifest([("patch_a", 0.0, 1.0), ("patch_b", 1.0, 2.0)])
        self.assertEqual(manifest["space"]["scalar_ndof"], 45)
        self.assertEqual(len(manifest["c0_faces"]), 1)
        left, right = manifest["cells"]
        left_map = set(left["scalar_dofs"])
        right_map = set(right["scalar_dofs"])
        self.assertEqual(len(left_map & right_map), 9)
        ratios = []
        for local_a, local_b in manifest["c0_faces"][0]["local_node_pairs"]:
            self.assertEqual(left["scalar_dofs"][local_a], right["scalar_dofs"][local_b])
            a, b = left["controls_homogeneous"][local_a], right["controls_homogeneous"][local_b]
            np.testing.assert_allclose(np.asarray(a[:3]) / a[3], np.asarray(b[:3]) / b[3], atol=2e-14, rtol=2e-14)
            ratios.append(a[3] / b[3])
        np.testing.assert_allclose(ratios, np.full(9, 1.4), atol=3e-16, rtol=3e-16)
        self._assert_affine_patch(manifest, volume=2.0)

    def test_constant_surface_traction_area_resultant_and_moment(self) -> None:
        manifest = make_manifest([("patch", 0.0, 1.0)])
        traction = np.array([2.0, -1.0, 0.5])
        load = oracle.integrate_surface_load(
            manifest,
            [{"patch": "patch", "side": "u1"}],
            lambda _point, _normal: traction,
            order=3,
        )
        np.testing.assert_allclose(load.area, 1.0, atol=2e-14, rtol=2e-14)
        np.testing.assert_allclose(load.resultant, traction, atol=2e-14, rtol=2e-14)
        np.testing.assert_allclose(load.moment, np.cross([1.0, 0.5, 0.5], traction), atol=2e-14, rtol=2e-14)
        np.testing.assert_allclose(np.sum(load.vector.reshape(-1, 3), axis=0), traction, atol=2e-14, rtol=2e-14)

    def test_fieldcraft_reference_solve_remains_gate_locked(self) -> None:
        with self.assertRaisesRegex(oracle.FieldCraftGateError, "raw-NURBS"):
            oracle.solve_fieldcraft_reference()
        status = json.loads(
            (Path(__file__).resolve().parent / "fieldcraft_pre_run_gate_status.json").read_text()
        )
        self.assertFalse(status["fieldcraft_solve_enabled"])
        self.assertNotIn("actual_gismo_mapper_permutation_for_all_15_manifests", status["pending"])
        self.assertEqual(status["passed"]["actual_gismo_mapper_permutation_for_all_15_manifests"]["status"], "passed")
        self.assertEqual(status["passed"]["independent_analytic_geometry_oracle_for_five_fixtures"]["status"], "passed_by_pinned_artifact")
        self.assertNotIn("fieldcraft_support_load_design_face_mapping_and_q16_geometry", status["pending"])
        self.assertEqual(
            status["passed"]["fieldcraft_support_load_design_face_mapping_and_q16_geometry"]["status"],
            "passed",
        )
        self.assertIn("fieldcraft_h0_q16_cross_check", status["pending"])
        self.assertEqual(status["passed"]["gismo_wrapper_asymmetric_xml_witness"]["status"], "owner_reported_pass")
        self.assertIn("not FieldCraft mapper qualification", status["passed"]["gismo_wrapper_asymmetric_xml_witness"]["scope"])


if __name__ == "__main__":
    unittest.main()
