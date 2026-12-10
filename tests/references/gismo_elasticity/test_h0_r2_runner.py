from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[3]
RUNNER_PATH = ROOT / "scripts/benchmarking/gismo_fieldcraft/run_h0_r2.py"
SPEC = importlib.util.spec_from_file_location("fieldcraft_h0_r2_runner", RUNNER_PATH)
assert SPEC is not None and SPEC.loader is not None
runner = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(runner)


class R2RunnerSafetyTests(unittest.TestCase):
    def test_preflight_comparison_rejects_modified_plan_and_job(self) -> None:
        plan = {"schema": runner.PLAN_SCHEMA, "status": "preflight_passed_no_solver_invoked"}
        jobs = {"q16": b'{"order":16}\n'}
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            plan_path = root / "plan.json"
            plan_path.write_bytes(runner._canonical_plan_bytes(plan))
            job_path = root / runner.OUTPUT_RELATIVE / "q16" / "mechanical-job.json"
            job_path.parent.mkdir(parents=True)
            job_path.write_bytes(jobs["q16"])
            validation = job_path.parent / "gismo-validation.json"
            validation.write_text("{}")
            with patch.object(runner, "_validate_gismo_preflight_output"):
                runner._verify_preflight_outputs(root, plan_path, plan, jobs)

            tampered_plan = json.loads(plan_path.read_bytes())
            tampered_plan["commands"] = {"q16": {"rust_kf": ["/bin/true"]}}
            plan_path.write_bytes(runner._canonical_plan_bytes(tampered_plan))
            with self.assertRaisesRegex(runner.R2Error, "recomputed from pinned inputs"):
                with patch.object(runner, "_validate_gismo_preflight_output"):
                    runner._verify_preflight_outputs(root, plan_path, plan, jobs)

            plan_path.write_bytes(runner._canonical_plan_bytes(plan))
            job_path.write_bytes(b'{"order":8}\n')
            with self.assertRaisesRegex(runner.R2Error, "exact pinned selector translation"):
                with patch.object(runner, "_validate_gismo_preflight_output"):
                    runner._verify_preflight_outputs(root, plan_path, plan, jobs)

    def test_run_stage_preserves_driver_json_and_captures_logs(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            output = root / "results/q16/rust_kf.json"
            code = (
                "import json,sys; p=sys.argv[1]; "
                "open(p,'x').write(json.dumps({'mechanics_solved':False})); "
                "print('driver published JSON')"
            )
            runner._run_stage(root, "q16", "rust_kf", ["python3", "-c", code, str(output)], output)
            self.assertEqual(json.loads(output.read_text()), {"mechanics_solved": False})
            logs = root / runner.OUTPUT_RELATIVE / "q16"
            self.assertEqual((logs / "rust_kf.stdout.log").read_text().strip(), "driver published JSON")
            self.assertEqual((logs / "rust_kf.stderr.log").read_bytes(), b"")

    def test_declared_output_uses_the_pinned_command_path(self) -> None:
        root = Path("/work/tree")
        command = ["/bin/assembly", "--r2", "manifest.json", "q16", "docs/results/rust-kf.json"]
        self.assertEqual(
            runner._declared_output(root, command),
            root / "docs/results/rust-kf.json",
        )

    def test_reused_q16_assembly_requires_exact_hash_and_metadata(self) -> None:
        plan = {
            "inputs": {
                "h0_manifest": {"sha256": "m"},
                "source_model": {"sha256": "s"},
                "binary:rust_kf": {"sha256": "b"},
            }
        }
        record = {
            "schema": "rust_gismo_fieldcraft_h0_assembly_v1",
            "execution_protocol": "fieldcraft_h0_r2",
            "case": "x64_y64",
            "level": 0,
            "quadrature_order": 16,
            "source_manifest_sha256": "m",
            "source_model_sha256": "s",
            "assembly_binary_sha256": "b",
            "mechanics_solved": False,
            "patch_count": 10,
            "scalar_dof_count": 171,
            "vector_dof_count": 513,
        }
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            output = root / runner.OUTPUT_RELATIVE / "q16" / "rust-kf.json"
            output.parent.mkdir(parents=True)
            output.write_text(json.dumps(record, sort_keys=True, separators=(",", ":")))
            (output.parent / "rust_kf.stdout.log").write_text("assembly complete\n")
            (output.parent / "rust_kf.stderr.log").write_bytes(b"")
            runner._verify_reused_rust_kf(root, plan, runner.sha256_file(output))
            with self.assertRaisesRegex(runner.R2Error, "artifact differs"):
                runner._verify_reused_rust_kf(root, plan, "0" * 64)

    def test_command_plan_has_fixed_orders_and_no_environment_authorization(self) -> None:
        self.assertEqual(runner.ORDERS, (16, 32))
        self.assertFalse(hasattr(runner.parse_args(["--preflight"]), "plan"))


if __name__ == "__main__":
    unittest.main()
