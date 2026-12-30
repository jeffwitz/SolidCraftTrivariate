"""Run with the reference environment, separate from the lightweight tests."""

import unittest
import numpy as np
import meridian
import interior
from meridian import straight_check, STATION
from finish_spans import candidates
from observations import superpose
from stress import rotate, tensor, vm, principal, traction, gap_metrics


class Checks(unittest.TestCase):
    def test_cylindrical(self):
        strain = tensor([[0, 40, 0, 0, 0, 0], [0, 0, 0, 0, 0, -12]])
        s = rotate(strain, 90)
        np.testing.assert_allclose(s[:, 0, 0], [40, 0], atol=1.0e-12)
        np.testing.assert_allclose(s[:, 0, 2], [0, -12], atol=1.0e-12)
        np.testing.assert_allclose(vm(s), [40, 12 * 3**0.5])
        np.testing.assert_allclose(principal(s), [40, 12])
        np.testing.assert_allclose(traction(s, [0, 90]), [40, 12])

    def test_probe_sides(self):
        from paired import compare_rows

        p = dict(at=[0] * 3, stress=[0] * 6, displacement=[0] * 3, parent=7)
        q = dict(p, stress=[1] + [0] * 5, parent=8)
        row = compare_rows([p], [q], require_address=False)
        self.assertEqual(row["mismatched_stress"], 1)
        self.assertEqual(row["different_parents"], 1)
        with self.assertRaises(ValueError):
            compare_rows([p], [q], require_address=True)
        for changed in (
            dict(q, parent=p["parent"]),
            dict(q, displacement=[1, 0, 0]),
            dict(q, at=[0, 1, 0]),
        ):
            with self.assertRaises(ValueError):
                compare_rows([p], [changed], require_address=False)

    def test_pressure(self):
        t = tensor([[-50, -50, -50, 0, 0, 0]])
        self.assertAlmostEqual(float(vm(t)[0]), 0.0)
        self.assertAlmostEqual(float(principal(t)[0]), -50.0)

    def test_superposition(self):
        p = {"at": [0] * 3, "displacement": [0, -1, 0], "stress": [1, 2, 3, 4, 5, 6]}
        q = dict(p, displacement=[0, 1, 1], stress=[-1, -2, -3, -4, -5, -6])
        a, b = [dict(step=s, points=[x]) for s, x in [("SYM", p), ("ANTI", q)]]
        pair = superpose([a, b])
        np.testing.assert_array_equal(pair[0]["stress"], [0] * 6)
        np.testing.assert_array_equal(pair[0]["displacement"], [0, 0, 1])
        q["at"] = [1, 0, 0]
        self.assertRaises(ValueError, superpose, [a, b])

    def test_host_comparison_does_not_drop_a_component(self):
        from host_probes import matching

        self.assertAlmostEqual(matching([1.0, 0.0], [1.0, 1.0e-9]), 1.0e-9)
        for v in ([1.0, 0.001], [1.0, float("nan")], [1.0]):
            with self.assertRaises(ValueError):
                matching([1.0, 0.0], v)

    def test_one_sided(self):
        angles = [STATION + s * h for h in (0.1, 0.01, 0.001) for s in (-1, 1)]
        step = [5 + float(a > STATION) for a in angles]
        np.testing.assert_allclose(gap_metrics(step, angles, STATION), 1.0)
        np.testing.assert_allclose(
            gap_metrics(angles, angles, STATION), [0.2, 0.02, 0.002]
        )

    def test_first_span_is_local(self):
        # Permute the normal axis and the outward side. No coordinates or
        # model-specific names enter the boundary-only rule.
        for axis in range(3):
            for upper in (False, True):
                body = {
                    "parents": [{"id": "other"}],
                    "boundary_regions": [
                        {
                            "lineage": {"role": "edge_finish"},
                            "region": {
                                "parent": "other",
                                "axis": axis,
                                "upper": upper,
                                "domain": [[[0, 1], [1, 1]], [[0, 1], [1, 2]]],
                            },
                        }
                    ],
                }
                grid = {"knots": [[[0, 0.25, 0.5, 1]] * 3]}
                lines = candidates(body, grid, 2, False)
                self.assertEqual(len(lines), 2)
                self.assertTrue(all(a == axis for _, a, _, _ in lines))
                self.assertEqual(
                    sorted(n / d for _, _, n, d in lines),
                    [0.75, 0.875] if upper else [0.0625, 0.125],
                )
                self.assertEqual(len(candidates(body, grid, 2, True)), 6)

    def test_material_side_samples(self):
        points = list(interior.stations(STATION))
        self.assertEqual(len(points), 90)
        patches = meridian.geometry(16, False)
        origins = {interior.coordinates(patches, w)[0] for w in points}
        self.assertEqual(origins, {0, 3, 5})
        # A linear axial extension z -> z / E is reproduced exactly even
        # on the graded plane patches. A rigid axial translation vanishes
        # on the curved band too.
        ids = {}
        cells = [meridian.nodes(p, ids) for p in patches]
        u = np.zeros(len(ids) * 2)
        u[1::2] = 1.0
        checks = list(meridian.inspection(patches, cells, u))
        np.testing.assert_allclose([w["stress"] for w in checks], 0, atol=1e-8)
        u[1::2] = np.asarray(list(ids))[:, 1] / meridian.E
        expected = meridian.material()[:, 1] / meridian.E
        for w in meridian.inspection(patches, cells, u):
            if w["ray"] == "wall":
                np.testing.assert_allclose(
                    np.array(w["stress"])[[0, 2, 1, 4]], expected, atol=1e-9
                )

    def test_straight_annulus(self):
        self.assertLess(straight_check(), 1.0e-10)


if __name__ == "__main__":
    unittest.main()
