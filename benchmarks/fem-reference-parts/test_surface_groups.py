"""Keep B-rep face identities separate from Code_Aster's short group names."""

import math
import unittest

from ledger import levels
from step_check import parse_aster_version, surface_groups, verify_probes


class SurfaceGroupMapping(unittest.TestCase):
    def test_multiple_persistent_faces_share_one_solver_group(self):
        case = {"sets": {"FIXED": ["F8:side:l1", "F8:side:l2"], "LOAD": "F10:side:l1"}}
        groups, owner = surface_groups(
            case, ["F8:side:l1", "F8:side:l2", "F10:side:l1", "F2:top"]
        )
        self.assertEqual(groups, {"FIXED": ["F8:side:l1", "F8:side:l2"], "LOAD": ["F10:side:l1"]})
        self.assertEqual(owner, {"F8:side:l1": "FIXED", "F8:side:l2": "FIXED", "F10:side:l1": "LOAD"})

    def test_refuses_missing_or_ambiguous_faces(self):
        with self.assertRaisesRegex(ValueError, "not found"):
            surface_groups({"sets": {"FIXED": ["F8:side:l2"]}}, ["F8:side:l1"])
        with self.assertRaisesRegex(ValueError, "multiple groups"):
            surface_groups({"sets": {"FIXED": ["F8:side:l1"], "LOAD": ["F8:side:l1"]}}, ["F8:side:l1"])
        with self.assertRaisesRegex(ValueError, "duplicate persistent STEP"):
            surface_groups(
                {"sets": {"FIXED": ["F8:side:l1"]}},
                ["F8:side:l1", "F8:side:l1"],
            )

    def test_refuses_solver_group_names_that_do_not_fit_aster(self):
        for name in ("F8:SIDE", "TOO_LONG_NAME", "bad"):
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "group name"):
                surface_groups({"sets": {name: ["F8:side:l1"]}}, ["F8:side:l1"])

    def test_uniform_reference_ladder_does_not_add_graded_meshes(self):
        case = {"tet": [26.748641, 17.021862, 11.014146], "tet_uniform_only": True}
        self.assertEqual(levels(case), [(False, 26.748641), (False, 17.021862), (False, 11.014146)])
        self.assertEqual(len(levels({"tet": [27.0, 17.0, 11.0]})), 6)

    def test_extracts_clean_version_from_runner_warning(self):
        report = (
            "WARNING: preferences directory is read-only\n"
            "code_aster 18.2.1 (n/a)\n"
        )
        self.assertEqual(parse_aster_version(report), "18.2.1")
        with self.assertRaisesRegex(ValueError, "version not found"):
            parse_aster_version("solver started")


class ProbeBoundaryCheck(unittest.TestCase):
    class SurfaceModel:
        def __init__(self, inside=True, projected=(1.0, 2.0, 3.0)):
            self.inside = inside
            self.projected = projected

        def getClosestPoint(self, dim, tag, point):
            self.assert_surface(dim, tag)
            return self.projected, [0.5, 0.5]

        def isInside(self, dim, tag, parameter, parametric=False):
            self.assert_surface(dim, tag)
            if not parametric or parameter != [0.5, 0.5]:
                raise AssertionError((parametric, parameter))
            return self.inside

        @staticmethod
        def assert_surface(dim, tag):
            if dim != 2 or tag != 8:
                raise AssertionError((dim, tag))

    def test_accepts_probe_on_the_declared_loaded_face(self):
        case = {"points": [[1.0, 2.0, 3.0]], "probe_set": "LOAD"}
        result = verify_probes(
            self.SurfaceModel(), case, {"LOAD": ["F10:side"]}, {8: "F10:side"}, 100
        )
        self.assertEqual(result[0]["face"], "F10:side")
        self.assertEqual(result[0]["distance_mm"], 0.0)

    def test_refuses_probe_outside_trimmed_face_even_if_underlying_surface_projects(self):
        case = {"points": [[1.0, 2.0, 3.0]], "probe_set": "LOAD"}
        with self.assertRaisesRegex(ValueError, "projects outside"):
            verify_probes(
                self.SurfaceModel(inside=False),
                case,
                {"LOAD": ["F10:side"]},
                {8: "F10:side"},
                100,
            )

    def test_refuses_probe_outside_the_relative_boundary_tolerance(self):
        case = {"points": [[1.0, 2.0, 3.0]], "probe_set": "LOAD"}
        with self.assertRaisesRegex(ValueError, "from LOAD faces"):
            verify_probes(
                self.SurfaceModel(projected=(1.0, 2.0, 3.001)),
                case,
                {"LOAD": ["F10:side"]},
                {8: "F10:side"},
                100,
            )

    def test_requires_named_probe_group_and_finite_xyz(self):
        with self.assertRaisesRegex(ValueError, "probe_set"):
            verify_probes(
                self.SurfaceModel(),
                {"points": [[1.0, 2.0, 3.0]]},
                {"LOAD": ["F10:side"]},
                {8: "F10:side"},
                100,
            )
        with self.assertRaisesRegex(ValueError, "finite 3D"):
            verify_probes(
                self.SurfaceModel(),
                {"points": [[math.nan, 2.0, 3.0]], "probe_set": "LOAD"},
                {"LOAD": ["F10:side"]},
                {8: "F10:side"},
                100,
            )


if __name__ == "__main__":
    unittest.main()
