from __future__ import annotations

import copy
import hashlib
import json
import os
import subprocess
import sys
import unittest
from argparse import Namespace
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
REFERENCE = Path(__file__).resolve().parent
REPORT_SHA256 = "be7193a05ab006bf42b1dc76656c6eb1d1592c6aefe92e4f6fb7a7bebb0d6a82"
REPORT_FILE_SHA256 = "d65aa713e74556258250a5ff954595596433cf1973b10d7bf75d9e06cefb7dcb"
sys.path.insert(0, str(ROOT / "scripts/benchmarking/gismo_fieldcraft"))
import campaign_environment  # noqa: E402


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


class CampaignEnvironmentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.report_bytes = (REFERENCE / "campaign_environment.json").read_bytes()
        cls.report = json.loads(cls.report_bytes)

    def capture_args(self) -> Namespace:
        paths = self.report["capture_paths"]
        return Namespace(
            root=Path(paths["repository_root"]),
            rust_binary=Path(self.report["campaign_executables"]["rust_cli"]["path"]),
            mapper_binary=Path(self.report["read_only_audit_executables"]["native_gismo_mapper"]["path"]),
            surface_binary=Path(self.report["read_only_audit_executables"]["native_gismo_surface_integral"]["path"]),
            gismo_source=Path(paths["gismo_source"]),
            gselasticity_source=Path(paths["gsElasticity_source"]),
            gismo_build=Path(paths["gismo_build"]),
            mapper_build=Path(paths["gismo_audit_build"]),
            gismo_install=Path(paths["gismo_install"]),
            gismo_campaign_binary=None,
        )

    def test_artifact_hash_and_frozen_environment_identity(self) -> None:
        self.assertEqual(sha256(self.report_bytes), REPORT_FILE_SHA256)
        report_payload = copy.deepcopy(self.report)
        recorded_sha = report_payload.pop("manifest_sha256")
        self.assertEqual(recorded_sha, REPORT_SHA256)
        self.assertEqual(sha256(campaign_environment.canonical_bytes(report_payload)), recorded_sha)
        self.assertEqual(self.report["schema"], "fieldcraft_campaign_environment_v1")
        self.assertEqual(self.report["frozen_protocol_commit"], "17cb84e39a15d44f8fa58e248790ad2de18fdeba")
        self.assertEqual(self.report["frozen_input_revision"], "8f9639ebc8ab888918dc3722b052476c25911287")
        self.assertEqual(self.report["qualification"], "read_only_pre_run_environment_capture; no_fieldcraft_mechanics_assembly_or_solve")
        self.assertFalse(self.report["fieldcraft_mechanics_assembled_or_solved"])

    def test_required_host_and_build_fields_are_recorded(self) -> None:
        for key in ("operating_system", "cpu", "cpu_affinity", "clock_governor", "memory", "process_thread_limits"):
            self.assertIn(key, self.report)
        identity = self.report["cpu"]["cpu_identities"][0]
        for key in ("vendor_id", "cpu family", "model", "model name", "stepping", "microcode"):
            self.assertIn(key, identity)
        self.assertIn("kernel", self.report["operating_system"])
        self.assertIn("rlimits", self.report["process_thread_limits"])
        self.assertIn("cgroup_limits", self.report["process_thread_limits"])
        self.assertEqual(identity["model name"], "Intel(R) Core(TM) Ultra 5 228V")
        self.assertEqual(identity["stepping"], "1")
        self.assertEqual(identity["microcode"], "0x125")
        self.assertEqual(self.report["cpu"]["highest_capacity_logical_cpu_ids"], [0, 1, 2, 3])
        self.assertEqual(self.report["cpu_affinity"]["current_process_allowed_logical_cpu_ids"], list(range(8)))
        self.assertEqual(self.report["clock_governor"]["unique_values"], ["powersave"])
        self.assertIn("CMAKE_CXX_FLAGS_RELEASE", self.report["toolchains"]["gismo_build"]["settings"])
        self.assertIn("RUSTFLAGS", self.report["compiler_build_environment_variables"])
        self.assertEqual(self.report["toolchains"]["expected_protocol_pins_match"], {
            "rustc": True,
            "cargo": True,
            "gnu_gxx": True,
            "cmake": True,
            "python": True,
            "numpy": True,
            "scipy": True,
            "gismo": True,
            "gsElasticity": True,
            "gismo_release_build_flags_and_configuration": True,
            "rust_default_release_profile_without_overrides": True,
            "rust_binary": True,
        })

    def test_executable_and_frozen_input_hashes_are_complete(self) -> None:
        executables = self.report["campaign_executables"]
        audits = self.report["read_only_audit_executables"]
        self.assertEqual(executables["rust_cli"]["sha256"], "55c179ac42c3880682c80de843b745b35fda41b4f0aa4138924eba7189238ed8")
        self.assertIsNone(executables["gismo_campaign_mechanics_driver"])
        self.assertEqual(audits["native_gismo_mapper"]["sha256"], "423a08aaf6d7e719c691bacfe65f4e88153e548c96539b9fea38c82713a8e8bc")
        self.assertEqual(audits["native_gismo_surface_integral"]["sha256"], "674bffc242f73fce55bdb09e3e0d86c623dd35592a95d7f8b9c04d0d66d7f6d4")
        inputs = self.report["input_hashes"]
        self.assertEqual(len(inputs["fifteen_neutral_manifests"]), 15)
        self.assertEqual(len(inputs["five_recipe_and_model_pairs"]), 5)
        all_digests = [
            *inputs["repository_files"].values(),
            *inputs["fifteen_neutral_manifests"].values(),
        ]
        for pair in inputs["five_recipe_and_model_pairs"].values():
            all_digests.extend(pair.values())
        self.assertEqual(len(all_digests), 44)
        self.assertTrue(all(len(digest) == 64 for digest in all_digests))

    def test_campaign_remains_blocked_and_checker_rejects_environment_drift(self) -> None:
        readiness = self.report["campaign_readiness"]
        self.assertTrue(readiness["environment_capture_complete"])
        self.assertTrue(readiness["frozen_toolchain_pins_match"])
        self.assertFalse(readiness["h0_pilot_authorized"])
        self.assertFalse(readiness["corpus_campaign_ready"])
        self.assertFalse(readiness["gismo_campaign_driver_hash_recorded"])
        self.assertTrue(any("pilot sequence" in item for item in readiness["blockers"]))
        self.assertTrue(readiness["process_local_wrapper_verified_by_no_solve_test"])
        self.assertEqual(self.report["process_local_protocol_wrapper"]["thread_controls"], campaign_environment.THREAD_CONTROLS)
        gate = json.loads((REFERENCE / "fieldcraft_pre_run_gate_status.json").read_bytes())
        self.assertFalse(gate["fieldcraft_solve_enabled"])
        self.assertEqual(gate["passed"]["campaign_environment_snapshot"]["embedded_manifest_sha256"], REPORT_SHA256)
        self.assertEqual(gate["passed"]["raw_nurbs_rust_path_test"]["status"], "passed")
        self.assertIn("fieldcraft_h0_q16_cross_check", gate["pending"])
        self.assertIn("campaign_mechanics_executable", gate["pending"])
        current = copy.deepcopy(self.report)
        campaign_environment.verify_match(self.report, current)
        current["cpu_affinity"]["current_process_allowed_logical_cpu_ids"] = [0]
        with self.assertRaisesRegex(ValueError, "environment differs"):
            campaign_environment.verify_match(self.report, current)

    def test_process_local_wrapper_sets_only_child_affinity_and_thread_environment(self) -> None:
        parent_affinity = sorted(os.sched_getaffinity(0))
        parent_environment = {name: os.environ.get(name) for name in campaign_environment.THREAD_CONTROLS}
        governor_path = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor")
        governor_before = governor_path.read_text().strip()
        code = (
            "import json,os,pathlib; "
            "keys=('OMP_NUM_THREADS','OMP_DYNAMIC','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'); "
            "p=pathlib.Path('/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor'); "
            "print(json.dumps({'affinity':sorted(os.sched_getaffinity(0)),'threads':{k:os.environ.get(k) for k in keys},'governor':p.read_text().strip()},sort_keys=True))"
        )
        wrapper = ROOT / "scripts/benchmarking/gismo_fieldcraft/with_campaign_environment.py"
        completed = subprocess.run(
            [sys.executable, str(wrapper), "--manifest", str(REFERENCE / "campaign_environment.json"),
             "--cpu", "0", "--", sys.executable, "-c", code],
            check=True,
            capture_output=True,
            text=True,
        )
        witness = json.loads(completed.stdout)
        self.assertEqual(witness["affinity"], [0])
        self.assertEqual(witness["threads"], campaign_environment.THREAD_CONTROLS)
        self.assertEqual(witness["governor"], governor_before)
        self.assertEqual(sorted(os.sched_getaffinity(0)), parent_affinity)
        self.assertEqual({name: os.environ.get(name) for name in parent_environment}, parent_environment)
        self.assertEqual(governor_path.read_text().strip(), governor_before)

    def test_capture_is_deterministic_and_matches_the_frozen_snapshot(self) -> None:
        first = campaign_environment.capture(self.capture_args())
        second = campaign_environment.capture(self.capture_args())
        self.assertEqual(campaign_environment.render(first), self.report_bytes)
        self.assertEqual(campaign_environment.render(second), self.report_bytes)


if __name__ == "__main__":
    unittest.main()
