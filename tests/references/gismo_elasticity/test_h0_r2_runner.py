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

    def test_command_plan_has_fixed_orders_and_no_environment_authorization(self) -> None:
        self.assertEqual(runner.ORDERS, (16, 32))
        self.assertFalse(hasattr(runner.parse_args(["--preflight"]), "plan"))


if __name__ == "__main__":
    unittest.main()
