"""Default routing is a pre-assembly decision on the native job."""

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
HELPERS = ROOT / "target/release/examples"
POCKET = ROOT / "docs/results/tutorial-pocket"
sys.path.insert(0, str(ROOT / "scripts"))
from physical_desktop import read_checked  # noqa: E402


@unittest.skipUnless(
    (HELPERS / "physical-grid-cells").is_file(), "build physical-grid-cells"
)
class PhysicalDefault(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.model = self.folder / "feature.json"
        self.model.write_bytes((POCKET / "feature.json").read_bytes())
        self.job = json.loads((POCKET / "job.json").read_bytes())
        self.job["order"] = 4
        self.job_path = self.folder / "job.json"
        self.out = self.folder / "solution"

    def solve(self, *options, success=True):
        self.job_path.write_text(json.dumps(self.job))
        cmd = [
            sys.executable,
            ROOT / "scripts/solve_native.py",
            "--engine",
            "rust",
            "--model",
            self.model,
            "--job",
            self.job_path,
            "--output",
            self.out,
            *options,
        ]
        env = dict(os.environ, SCT_DESKTOP_RAILS="off", SCT_PHYSICAL_GRID="auto")
        env.pop("PYTHONPATH", None)
        result = subprocess.run(cmd, capture_output=True, text=True, env=env)
        self.assertEqual(result.returncode == 0, success, result.stderr)
        self.calls = json.loads((self.out / "commands.json").read_bytes())
        if success:
            return json.loads((self.out / "result.json").read_bytes())
        self.assertFalse((self.out / "result.json").exists())
        self.assertEqual(len(self.calls), 1)
        if "--thb-levels" in options or "--adaptive-thb" in options:
            self.assertEqual(self.calls[0]["exit_code"], 3)
        else:
            self.assertNotEqual(self.calls[0]["exit_code"], 3)

    def test_explicit_thb_does_not_fall_back_to_fitted(self):
        self.job["order"] = 3
        self.solve("--thb-levels", "1", success=False)
        self.assertIn("order", self.calls[0]["stdout"])

    def test_adaptive_request_is_explicit_and_never_switches_space(self):
        self.job["order"] = 3
        self.solve("--adaptive-thb", "--max-dofs", "1000", success=False)
        self.assertIn("order", self.calls[0]["stdout"])
        self.assertEqual(self.calls[0]["argv"][-2:], ["5", "1000"])

    def test_native_default_and_stale_result(self):
        solution = self.solve()
        self.assertEqual(solution["field_basis"], "physical_q2_c1")
        self.assertEqual(solution["c0_only_faces"], 0)
        self.assertGreater(solution["equilibrium_indicator"]["indicator"], 0)
        self.assertTrue(solution["equilibrium_leaf"])
        self.assertLessEqual(solution["free_dofs"], 16500)
        self.assertLess(solution["relative_residual"], 1e-8)
        self.assertEqual(len(self.calls), 1)
        self.assertEqual(
            self.model.read_bytes(), (POCKET / "feature.json").read_bytes()
        )
        self.job_path.write_bytes(b"{}")
        with self.assertRaisesRegex(ValueError, "changed"):
            read_checked(solution, self.model, self.job_path)

    def test_vtu_samples_the_saved_leaf_field(self):
        try:
            import vtk
            from vtk.util.numpy_support import vtk_to_numpy
        except ImportError:
            self.skipTest("requires VTK")
        from native_result_view import export_result

        solution = self.solve()
        path = export_result(self.out, self.model, self.job_path, "rust")
        reader = vtk.vtkXMLUnstructuredGridReader()
        reader.SetFileName(str(path))
        reader.Update()
        grid = reader.GetOutput()
        scalar = grid.GetFieldData().GetArray("equilibrium_global")
        self.assertEqual(scalar.GetValue(0), solution["equilibrium_indicator"]["indicator"])
        samples = vtk_to_numpy(grid.GetCellData().GetArray("equilibrium_leaf"))
        self.assertEqual(len(samples), grid.GetNumberOfCells())
        self.assertGreater(len(set(samples)), 1)
        self.assertTrue(set(samples) <= set(solution["equilibrium_leaf"]))

    def test_no_retry_after_failed_certification(self):
        self.job["plan"]["max_cells"] = 1
        self.solve("--desktop", success=False)
        self.assertIn("physical_desktop.py", self.calls[0]["argv"][1])

    def test_edited_history_is_rejected(self):
        f = json.loads(self.model.read_bytes())
        f["body_digest"] = "0" * 64
        self.model.write_text(json.dumps(f))
        self.solve(success=False)

    @unittest.skipUnless(
        (HELPERS / "solve_polynomial_native").is_file(), "build fitted solver"
    )
    def test_opt_out(self):
        solution = self.solve("--no-auto-continuity")
        self.assertNotEqual(solution.get("field_basis"), "physical_q2_c1")
        self.assertEqual(len(self.calls), 1)
        self.assertNotIn("--auto-continuity", self.calls[0]["argv"])

    @unittest.skipUnless(
        (HELPERS / "solve_polynomial_native").is_file(), "build fitted solver"
    )
    def test_preflight_switch_is_visible(self):
        self.job["order"] = 3
        solution = self.solve("--desktop")
        self.assertEqual([x["exit_code"] for x in self.calls], [3, 0])
        self.assertIn("order", solution["physical_grid_unavailable"])
        self.assertNotIn("equilibrium_indicator", solution)
        self.assertNotEqual(solution.get("field_basis"), "physical_q2_c1")
