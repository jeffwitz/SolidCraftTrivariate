from __future__ import annotations

import copy
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock


ROOT = Path(__file__).resolve().parents[3]
REFERENCE = Path(__file__).resolve().parent
REPORT_SHA256 = "2a806b69324fb27aacd3f280f35babf185b0a8715f8aaab5b556e527e8e03591"
REPORT_FILE_SHA256 = "a57694adf536f9df342503c1af07d90ef2b34fe19f0ff01b0190c4b5bf7a0bd3"
sys.path.insert(0, str(ROOT / "scripts/benchmarking/gismo_fieldcraft"))
import campaign_environment  # noqa: E402


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


class CampaignEnvironmentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.report_bytes = (REFERENCE / "campaign_environment.json").read_bytes()
        cls.report = json.loads(cls.report_bytes)

    def test_artifact_hash_and_frozen_environment_identity(self) -> None:
        self.assertEqual(sha256(self.report_bytes), REPORT_FILE_SHA256)
        report_payload = copy.deepcopy(self.report)
        recorded_sha = report_payload.pop("manifest_sha256")
        self.assertEqual(recorded_sha, REPORT_SHA256)
        self.assertEqual(sha256(campaign_environment.canonical_bytes(report_payload)), recorded_sha)
        self.assertEqual(self.report["schema"], "fieldcraft_campaign_environment_v1")
        self.assertEqual(
            self.report["frozen_protocol_commit"],
            "17cb84e39a15d44f8fa58e248790ad2de18fdeba",
        )
        self.assertEqual(
            self.report["frozen_input_revision"],
            "8f9639ebc8ab888918dc3722b052476c25911287",
        )
        self.assertEqual(
            self.report["qualification"],
            "read_only_pre_run_environment_capture; no_fieldcraft_mechanics_assembly_or_solve",
        )
        self.assertFalse(self.report["fieldcraft_mechanics_assembled_or_solved"])

    def test_required_host_and_build_fields_are_recorded(self) -> None:
        for key in (
            "operating_system",
            "cpu",
            "cpu_affinity",
            "clock_governor",
            "memory",
            "process_thread_limits",
        ):
            self.assertIn(key, self.report)
        identity = self.report["cpu"]["cpu_identities"][0]
        for key in (
            "vendor_id",
            "cpu family",
            "model",
            "model name",
            "stepping",
            "microcode",
        ):
            self.assertIn(key, identity)
        self.assertIn("kernel", self.report["operating_system"])
        self.assertIn("rlimits", self.report["process_thread_limits"])
        self.assertIn("cgroup_limits", self.report["process_thread_limits"])
        self.assertEqual(identity["model name"], "Intel(R) Core(TM) Ultra 5 228V")
        self.assertEqual(identity["stepping"], "1")
        self.assertEqual(identity["microcode"], "0x125")
        self.assertEqual(self.report["cpu"]["highest_capacity_logical_cpu_ids"], [0, 1, 2, 3])
        self.assertEqual(
            self.report["cpu_affinity"]["current_process_allowed_logical_cpu_ids"],
            list(range(8)),
        )
        self.assertEqual(self.report["clock_governor"]["unique_values"], ["powersave"])
        self.assertIn(
            "CMAKE_CXX_FLAGS_RELEASE",
            self.report["toolchains"]["gismo_build"]["settings"],
        )
        self.assertIn("RUSTFLAGS", self.report["compiler_build_environment_variables"])
        self.assertEqual(
            self.report["toolchains"]["expected_protocol_pins_match"],
            {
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
                "gismo_campaign_binary_built_in_pinned_build": True,
                "gismo_campaign_binary_recorded": True,
                "gismo_campaign_build_source_matches": True,
                "gismo_campaign_driver_uses_pinned_gnu_compiler": True,
                "gismo_campaign_gs_elasticity_source_matches": True,
                "gismo_campaign_release_configuration_matches": True,
                "gismo_campaign_runtime_libraries_pinned": True,
                "gismo_source_clean": True,
                "gsElasticity_source_clean": True,
                "gsEigen_source_clean": True,
                "rust_campaign_driver_sources_clean": True,
                "rust_h0_assembly_binary_recorded": True,
                "rust_production_source_matches_frozen_revision": True,
            },
        )

    def test_executable_and_frozen_input_hashes_are_complete(self) -> None:
        executables = self.report["campaign_executables"]
        audits = self.report["read_only_audit_executables"]
        self.assertEqual(
            executables["rust_cli"]["sha256"],
            "55c179ac42c3880682c80de843b745b35fda41b4f0aa4138924eba7189238ed8",
        )
        self.assertEqual(
            executables["gismo_campaign_mechanics_driver"]["sha256"],
            "c649ac374b90c61bc43247b8a7215b7a5f23cbd1ccacdf331405c5dbc11437d3",
        )
        self.assertEqual(
            audits["native_gismo_mapper"]["sha256"],
            "423a08aaf6d7e719c691bacfe65f4e88153e548c96539b9fea38c82713a8e8bc",
        )
        self.assertEqual(
            audits["native_gismo_surface_integral"]["sha256"],
            "674bffc242f73fce55bdb09e3e0d86c623dd35592a95d7f8b9c04d0d66d7f6d4",
        )
        inputs = self.report["input_hashes"]
        self.assertEqual(len(inputs["fifteen_neutral_manifests"]), 15)
        self.assertEqual(len(inputs["five_recipe_and_model_pairs"]), 5)
        all_digests = [
            *inputs["repository_files"].values(),
            *inputs["fifteen_neutral_manifests"].values(),
        ]
        for pair in inputs["five_recipe_and_model_pairs"].values():
            all_digests.extend(pair.values())
        self.assertEqual(len(all_digests), 56)
        self.assertTrue(all(len(digest) == 64 for digest in all_digests))

    def test_h0_pilot_authorized_but_corpus_remains_blocked_and_checker_rejects_drift(
        self,
    ) -> None:
        readiness = self.report["campaign_readiness"]
        self.assertTrue(readiness["environment_capture_complete"])
        self.assertTrue(readiness["frozen_toolchain_pins_match"])
        self.assertFalse(readiness["h0_pilot_authorized"])
        self.assertFalse(readiness["corpus_campaign_ready"])
        self.assertTrue(readiness["process_local_wrapper_verified_by_no_solve_test"])
        self.assertEqual(
            self.report["process_local_protocol_wrapper"]["thread_controls"],
            campaign_environment.THREAD_CONTROLS,
        )
        gate = json.loads((REFERENCE / "fieldcraft_pre_run_gate_status.json").read_bytes())
        self.assertTrue(gate["fieldcraft_solve_enabled"])
        self.assertEqual(
            gate["passed"]["campaign_environment_snapshot"]["embedded_manifest_sha256"],
            REPORT_SHA256,
        )
        self.assertEqual(
            gate["passed"]["campaign_environment_snapshot"]["file_sha256"],
            REPORT_FILE_SHA256,
        )
        self.assertEqual(gate["passed"]["raw_nurbs_rust_path_test"]["status"], "passed")
        self.assertIn("fieldcraft_h0_q16_cross_check", gate["pending"])
        self.assertNotIn("fieldcraft_h0_pilot_authorization", gate["pending"])
        self.assertEqual(
            gate["passed"]["owner_directed_h0_pilot_authorization"]["status"],
            "authorized",
        )
        current = copy.deepcopy(self.report)
        campaign_environment.verify_match(self.report, current)
        current["cpu_affinity"]["current_process_allowed_logical_cpu_ids"] = [0]
        with self.assertRaisesRegex(ValueError, "environment differs"):
            campaign_environment.verify_match(self.report, current)

    def test_verify_match_ignores_only_later_root_commit_identity(self) -> None:
        later_commit = copy.deepcopy(self.report)
        later_commit["pinned_sources"]["rust_campaign_driver"]["head"] = "e" * 40
        campaign_environment.verify_match(self.report, later_commit)

        changed_input = copy.deepcopy(later_commit)
        changed_input["input_hashes"]["repository_files"][
            "examples/gismo_fieldcraft_h0_assembly.rs"
        ] = "f" * 64
        with self.assertRaisesRegex(ValueError, "environment differs"):
            campaign_environment.verify_match(self.report, changed_input)

    def test_process_local_wrapper_sets_only_child_affinity_and_thread_environment(
        self,
    ) -> None:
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
            [
                sys.executable,
                str(wrapper),
                "--manifest",
                str(REFERENCE / "campaign_environment.json"),
                "--cpu",
                "0",
                "--",
                sys.executable,
                "-c",
                code,
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        witness = json.loads(completed.stdout)
        self.assertEqual(witness["affinity"], [0])
        self.assertEqual(witness["threads"], campaign_environment.THREAD_CONTROLS)
        self.assertEqual(witness["governor"], governor_before)
        self.assertEqual(sorted(os.sched_getaffinity(0)), parent_affinity)
        self.assertEqual(
            {name: os.environ.get(name) for name in parent_environment},
            parent_environment,
        )
        self.assertEqual(governor_path.read_text().strip(), governor_before)

    def test_frozen_sequence_and_comparator_input_discovery(self) -> None:
        sequence = ROOT / campaign_environment.PILOT_SEQUENCE_RELATIVE
        self.assertEqual(
            campaign_environment.file_hash(sequence),
            campaign_environment.PILOT_SEQUENCE_SHA256,
        )
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self.assertTrue(
                set(campaign_environment.PILOT_COMPARATOR_RELATIVES).isdisjoint(
                    campaign_environment.fixed_input_paths(root)
                )
            )
            comparator = root / campaign_environment.PILOT_COMPARATOR_RELATIVES[0]
            comparator.parent.mkdir(parents=True)
            comparator.write_text("# frozen comparator\n")
            with self.assertRaisesRegex(ValueError, "source set is incomplete"):
                campaign_environment.fixed_input_paths(root)
            for relative in campaign_environment.PILOT_COMPARATOR_RELATIVES[1:]:
                (root / relative).write_text("# frozen comparator helper\n")
            fixed = campaign_environment.fixed_input_paths(root)
            self.assertTrue(set(campaign_environment.PILOT_COMPARATOR_RELATIVES).issubset(fixed))

    def test_nested_checkout_can_exclude_separately_pinned_source(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            subprocess.run(["git", "init", str(root)], check=True, capture_output=True)
            (root / "tracked.txt").write_text("pinned checkout\n")
            subprocess.run(["git", "-C", str(root), "add", "tracked.txt"], check=True)
            subprocess.run(
                [
                    "git",
                    "-C",
                    str(root),
                    "-c",
                    "user.name=Campaign Test",
                    "-c",
                    "user.email=campaign-test@example.invalid",
                    "commit",
                    "-m",
                    "fixture",
                ],
                check=True,
                capture_output=True,
            )
            nested = root / "optional/gsElasticity"
            nested.mkdir(parents=True)
            (nested / "source.cpp").write_text("independently pinned source\n")
            record = campaign_environment.git_source_record(
                root,
                exclude_paths=("optional/gsElasticity/",),
            )
        self.assertTrue(record["source_worktree_clean"])
        self.assertEqual(record["untracked_files"], {})

    def test_shared_library_record_does_not_require_executable_permission(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            library = Path(temporary) / "libgismo.so"
            library.write_bytes(b"shared-library witness")
            library.chmod(0o644)
            record = campaign_environment.file_record(library)
        self.assertEqual(record["sha256"], sha256(b"shared-library witness"))
        self.assertEqual(record["size_bytes"], len(b"shared-library witness"))

    def test_readiness_uses_recorded_sequence_and_requires_both_adapters(self) -> None:
        pins = {"all_protocol_pins": True}
        blockers = campaign_environment.readiness_blockers(
            True,
            pins,
            Path("rust-h0-kf"),
            Path("gismo-campaign"),
            campaign_environment.PILOT_SEQUENCE_SHA256,
        )
        self.assertEqual(blockers, [])
        blockers = campaign_environment.readiness_blockers(
            True,
            pins,
            None,
            None,
            campaign_environment.PILOT_SEQUENCE_SHA256,
        )
        self.assertIn("no Rust h0 K/F assembly adapter is pinned", blockers)
        self.assertIn(
            "no G+Smo campaign mechanics executable is pinned; available G+Smo binaries are audit-only",
            blockers,
        )
        self.assertFalse(any("pilot sequence" in blocker for blocker in blockers))
        stale = campaign_environment.readiness_blockers(True, pins, Path("rust"), Path("gismo"), "0" * 64)
        self.assertTrue(any("sequence" in blocker for blocker in stale))

    def test_cli_requires_rust_and_gismo_campaign_binaries_and_build(self) -> None:
        with self.assertRaises(SystemExit):
            campaign_environment.build_parser().parse_args(["capture", "--manifest", "unused.json"])

    def test_git_source_record_detects_staged_untracked_and_hashes_untracked(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            subprocess.run(["git", "init", str(root)], check=True, capture_output=True)
            subprocess.run(["git", "-C", str(root), "config", "user.name", "Synthetic"], check=True)
            subprocess.run(
                [
                    "git",
                    "-C",
                    str(root),
                    "config",
                    "user.email",
                    "synthetic@example.test",
                ],
                check=True,
            )
            tracked = root / "source.cpp"
            tracked.write_text("int frozen = 1;\n")
            subprocess.run(["git", "-C", str(root), "add", "source.cpp"], check=True)
            subprocess.run(
                ["git", "-C", str(root), "commit", "-m", "fixture"],
                check=True,
                capture_output=True,
            )
            clean = campaign_environment.git_source_record(root)
            self.assertTrue(clean["source_worktree_clean"])
            tracked.write_text("int staged = 2;\n")
            subprocess.run(["git", "-C", str(root), "add", "source.cpp"], check=True)
            untracked = root / "new_source.cpp"
            untracked.write_text("int new_input = 3;\n")
            dirty = campaign_environment.git_source_record(root)
            self.assertFalse(dirty["source_worktree_clean"])
            self.assertEqual(
                dirty["untracked_files"]["new_source.cpp"],
                sha256(untracked.read_bytes()),
            )
            self.assertNotEqual(clean["tracked_status_sha256"], dirty["tracked_status_sha256"])

    def test_git_source_record_does_not_confuse_excluded_build_outputs_with_source(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            subprocess.run(["git", "init", str(root)], check=True, capture_output=True)
            subprocess.run(["git", "-C", str(root), "config", "user.name", "Synthetic"], check=True)
            subprocess.run(
                [
                    "git",
                    "-C",
                    str(root),
                    "config",
                    "user.email",
                    "synthetic@example.test",
                ],
                check=True,
            )
            source = root / "source.cpp"
            source.write_text("int frozen = 1;\n")
            subprocess.run(["git", "-C", str(root), "add", "source.cpp"], check=True)
            subprocess.run(
                ["git", "-C", str(root), "commit", "-m", "fixture"],
                check=True,
                capture_output=True,
            )
            build_output = root / "campaign-build/CMakeCache.txt"
            build_output.parent.mkdir()
            build_output.write_text("build metadata")
            clean = campaign_environment.git_source_record(root, exclude_paths=("campaign-build/",))
            self.assertTrue(clean["source_worktree_clean"])
            self.assertEqual(clean["excluded_paths"], ["campaign-build/"])
            dirty_source = root / "unexpected.cpp"
            dirty_source.write_text("int unexpected = 2;\n")
            dirty = campaign_environment.git_source_record(root, exclude_paths=("campaign-build/",))
            self.assertFalse(dirty["source_worktree_clean"])
            self.assertEqual(
                dirty["untracked_files"]["unexpected.cpp"],
                sha256(dirty_source.read_bytes()),
            )

    def test_frozen_production_state_detects_untracked_files(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            subprocess.run(["git", "init", str(root)], check=True, capture_output=True)
            subprocess.run(["git", "-C", str(root), "config", "user.name", "Synthetic"], check=True)
            subprocess.run(
                [
                    "git",
                    "-C",
                    str(root),
                    "config",
                    "user.email",
                    "synthetic@example.test",
                ],
                check=True,
            )
            for name in ("src/lib.rs", "plugins/adapter.rs", "Cargo.lock"):
                path = root / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(f"fixture:{name}\n")
            subprocess.run(
                ["git", "-C", str(root), "add", "src", "plugins", "Cargo.lock"],
                check=True,
            )
            subprocess.run(
                ["git", "-C", str(root), "commit", "-m", "frozen"],
                check=True,
                capture_output=True,
            )
            revision = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"], text=True).strip()
            clean = campaign_environment.frozen_production_state(root, revision)
            self.assertTrue(clean["worktree_clean_against_frozen_revision"])
            extra = root / "src/generated.rs"
            extra.write_text("// untracked source\n")
            dirty = campaign_environment.frozen_production_state(root, revision)
            self.assertFalse(dirty["worktree_clean_against_frozen_revision"])
            self.assertEqual(dirty["untracked_files"]["src/generated.rs"], sha256(extra.read_bytes()))

    def test_cmake_driver_build_source_and_link_metadata_are_pinned(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "tools/gismo"
            source.mkdir(parents=True)
            build = root / "build"
            (build / "CMakeFiles/fieldcraft_elasticity.dir").mkdir(parents=True)
            (build / "CMakeCache.txt").write_text(f"CMAKE_HOME_DIRECTORY:INTERNAL={source}\nCMAKE_GENERATOR:INTERNAL=Unix Makefiles\nCMAKE_CXX_COMPILER:FILEPATH=/usr/bin/c++\nCMAKE_BUILD_TYPE:STRING=Release\n")
            (build / "Makefile").write_text("# generator input\n")
            link = build / "CMakeFiles/fieldcraft_elasticity.dir/link.txt"
            link.write_text("/usr/bin/c++ -o fieldcraft_elasticity\n")
            record = campaign_environment.cmake_build_record(
                build,
                {"path": "/usr/bin/c++"},
                expected_source=source,
                target="fieldcraft_elasticity",
            )
            self.assertEqual(record["source_directory"], str(source.resolve()))
            self.assertEqual(
                record["build_metadata_sha256"]["CMakeFiles/fieldcraft_elasticity.dir/link.txt"],
                sha256(link.read_bytes()),
            )
            with self.assertRaisesRegex(ValueError, "source differs"):
                campaign_environment.cmake_build_record(
                    build,
                    {"path": "/usr/bin/c++"},
                    expected_source=root,
                    target="fieldcraft_elasticity",
                )

    def test_effective_libraries_pin_the_pinned_gismo_install_without_execution(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            binary = root / "fieldcraft_elasticity"
            binary.write_bytes(b"not executed")
            install_lib = root / "install/lib"
            install_lib.mkdir(parents=True)
            gismo_real = install_lib / "libgismo.so.26.9.0"
            gismo_real.write_bytes(b"pinned gismo library")
            gismo_link = install_lib / "libgismo.so.26"
            gismo_link.symlink_to(gismo_real.name)
            system_lib = root / "libstdc++.so.6"
            system_lib.write_bytes(b"system library")
            ldd = f"\tlibgismo.so.26 => {gismo_link} (0x00007f0000000000)\n\tlibstdc++.so.6 => {system_lib} (0x00007f0000001000)\n"
            with mock.patch.object(campaign_environment.subprocess, "check_output", return_value=ldd):
                record = campaign_environment.effective_dynamic_libraries(binary, root / "install")
            self.assertTrue(record["pinned_gismo_library_match"])
            self.assertEqual(record["libraries"]["libgismo.so.26"]["path"], str(gismo_real.resolve()))
            self.assertEqual(
                record["libraries"]["libstdc++.so.6"]["sha256"],
                sha256(system_lib.read_bytes()),
            )
            wrong = ldd.replace(str(gismo_link), str(system_lib), 1)
            with mock.patch.object(campaign_environment.subprocess, "check_output", return_value=wrong):
                with self.assertRaisesRegex(ValueError, r"pinned G\+Smo library"):
                    campaign_environment.effective_dynamic_libraries(binary, root / "install")


if __name__ == "__main__":
    unittest.main()
