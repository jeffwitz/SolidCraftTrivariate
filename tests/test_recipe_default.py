"""Implicit/explicit selection, archives, native and raw-sweep jobs."""

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / "target/release/examples"
TUTORIAL = ROOT / "docs/results/tutorial-pocket"
sys.path.insert(0, str(ROOT / "scripts"))
from native_analysis.recipe_driver import BASIS, view  # noqa: E402
from physical_desktop import run  # noqa: E402


@unittest.skipUnless(
    all(
        (BIN / f).exists() for f in ("physical-grid-cells", "native_mechanics_witness")
    ),
    "build native tools",
)
class Default(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = Path(tmp.name)
        self.job = self.d / "job.json"
        self.out = self.d / "out"
        self.job.write_bytes((TUTORIAL / "job.json").read_bytes())
        subprocess.run(
            [BIN / "native_mechanics_witness", self.d, "extrusion"], check=True
        )
        self.p = self.d / "feature.json"

    def launch(self, *opts, success=True):
        before = self.p.read_bytes()
        env = dict(os.environ, SCT_PHYSICAL_GRID="auto")
        env.pop("PYTHONPATH", None)
        exe = [
            sys.executable,
            ROOT / "scripts/solve_native.py",
            "--engine",
            "rust",
            "--model",
            self.p,
            "--job",
            self.job,
            "--output",
            self.out,
            *opts,
        ]
        r = subprocess.run(exe, capture_output=True, env=env)
        self.assertEqual(self.p.read_bytes(), before)
        self.assertEqual(r.returncode == 0, success, r.stderr)
        path = self.out / "result.json"
        self.assertEqual(len(json.loads((self.out / "commands.json").read_bytes())), 1)
        if success:
            return json.loads(path.read_bytes())
        self.assertFalse(path.exists())
        return r.stderr

    def test_native(self):
        r = self.launch()
        self.assertEqual(r["field_basis"], BASIS)
        self.assertEqual(r["degree"], [4, 4, 3])
        self.assertEqual(r["c1_faces"], 36)
        np.testing.assert_allclose(r["reaction_force_n"], [0, 0, 192], atol=1.0e-9)
        self.assertFalse("equilibrium_indicator" in r)
        if __import__("importlib").util.find_spec("vtk"):
            from native_result_view import export_result

            self.assertTrue(export_result(self.out, self.p, self.job, "rust").exists())
        r["recipe_columns"][0]["layer"] = 1
        with self.assertRaisesRegex(ValueError, "chart archive"):
            view(r, self.p, self.job)
        self.job.write_text("{}")
        with self.assertRaisesRegex(ValueError, "changed"):
            view(r, self.p, self.job)

    def test_raw_blind(self):
        rec = json.loads(
            (ROOT / "docs/results/sweep-oracles/pocket-primary.json").read_bytes()
        )
        self.p.write_text(json.dumps(rec["recipe"]))
        r = self.launch()
        self.assertEqual(r["field_basis"], BASIS)
        self.assertAlmostEqual(r["reaction_force_n"][2], 576 - 12 * np.pi)
        self.assertAlmostEqual(
            r["strain_energy_n_mm"], rec["8"]["strain_energy_n_mm"], places=10
        )
        charts, _ = view(r, self.p, self.job)
        self.assertEqual(len(list(charts)), 88)

    def test_edited_history(self):
        self.p = TUTORIAL / "feature.json"
        err = self.launch("--preparation", "recipe", success=False)
        self.assertIn(b"edited history", err)

    def test_stale_definition(self):
        d = json.loads(self.p.read_bytes())
        d["body_digest"] = "0" * 64
        self.p.write_text(json.dumps(d))
        self.launch(success=False)

    def test_no_retry_after_assembly(self):
        self.out.mkdir()
        with (
            patch.dict(os.environ, SCT_PREPARATION="auto"),
            patch(
                "native_analysis.recipe_driver.solve",
                side_effect=ArithmeticError("linear solve failed"),
            ) as f,
        ):
            with self.assertRaises(ArithmeticError):
                run(self.p, self.job, self.out, BIN / "physical-grid-cells")
        self.assertEqual(f.call_count, 1)
        self.assertEqual(list(self.out.iterdir()), [])

    def test_changed_during_solve(self):
        self.out.mkdir()

        def changed(space, *args):
            self.job.write_text("{}")
            return np.zeros((space.size, 3)), {}

        with (
            patch.dict(os.environ, SCT_PREPARATION="recipe"),
            patch("native_analysis.recipe_driver.solve", side_effect=changed),
        ):
            with self.assertRaisesRegex(ValueError, "changed during"):
                run(self.p, self.job, self.out, BIN / "physical-grid-cells")
        self.assertEqual(list(self.out.iterdir()), [])

    def test_force_immersed(self):
        r = self.launch("--preparation", "immersed")
        self.assertEqual(r["field_basis"], "physical_q2_c1")
        self.assertNotIn("recipe_unavailable", r)

    def test_preflight_order(self):
        job = json.loads(self.job.read_bytes())
        job["order"] = 6
        self.job.write_text(json.dumps(job))
        r = self.launch(
            "--desktop", "--auto-continuity", "--field", "certified-polynomial-q2-c0"
        )
        self.assertEqual(r["field_basis"], "physical_q2_c1")
        self.assertIn("q >= 8", r["recipe_unavailable"])
