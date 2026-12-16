"""Desktop IPC, immutable studies and current-result identity."""

import hashlib
import json
from pathlib import Path
import random
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import native_simulation_bridge as bridge  # noqa: E402


class NativeCompanionTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name) / "companion"
        self.folder.mkdir()
        self.tools = {
            k: Path("/test") / k
            for k in ("cli", "rust-polynomial", "prepare-regular", "gismo", "mfem", "fieldcraft", "fieldcraft-cli", "paraview")
        }
        self.worker = bridge.Companion(self.folder, self.tools)
        self.worker.start()
        self.uuid = "study-body-0"
        self.request = self.make_request(210000)
        self.solves = 0

    def make_request(self, young):
        feature = {
            "schema": "native_feature_v1",
            "body_digest": f"test-{young}",
            "uuid": self.uuid,
        }
        data = json.dumps(feature).encode()
        digest = hashlib.sha256(data).hexdigest()
        (self.folder / f"native-{self.uuid}-{digest}.json").write_bytes(data)
        return dict(
            uuid=self.uuid,
            revision="sha256:" + digest,
            engine="rust",
            field="certified-polynomial-q2-c0",
            study_id=f"study-{young}",
            job={
                "schema": "solidcraft_mechanical_job_v1",
                "material": {"young_mpa": young},
            },
        )

    def simulate(self, request, on_solve=None):
        def run(args, **kwargs):
            self.solves += 1
            self.assertEqual(args[0], sys.executable)
            self.assertEqual(args[1], bridge.ROOT / "scripts/solve_native.py")
            self.assertEqual("--desktop" in args, request["field"] == "certified-polynomial-q2-c0")
            if "--desktop" in args:
                self.assertIn("--auto-continuity" if request.get("auto_continuity") else "--no-auto-continuity", args)
            if request.get("analysis_h_level", 0):
                level = args.index("--h-level")
                self.assertEqual(args[level + 1], str(request["analysis_h_level"]))
            self.assertEqual(self.status()["state"], "running")
            if on_solve:
                on_solve()
            out = args[args.index("--output") + 1]
            out.mkdir()
            bridge.write_json(
                out / "result.json",
                {
                    "strain_energy_n_mm": 1.0,
                    "reaction_force_n": [0, 0, -1.0],
                    "free_dofs": 15,
                    **({"continuity": "auto", "c1_faces": 6, "c1_interparent_faces": 1,
                        "c0_only_faces": 2} if request.get("auto_continuity") else {}),
                },
            )
            return SimpleNamespace(returncode=0)

        def export(out, model, job, engine):
            self.assertEqual(bridge.read_json(model)["uuid"], self.uuid)
            path = out / "fields.vtu"
            path.touch()
            return path

        bridge.write_json(self.folder / bridge.REQUEST, request)
        with (
            patch.object(bridge.subprocess, "run", run),
            patch.dict(
                sys.modules,
                {"native_result_view": SimpleNamespace(export_result=export)},
            ),
        ):
            self.assertTrue(self.worker.consume())
        return self.status()

    def test_equilibrium_and_unverified_stress_warnings(self):
        missing = self.simulate(self.request)
        self.assertIn("Équilibre local non évalué", missing["message"])
        self.assertIn("Pics de contrainte non vérifiés", missing["message"])
        present = self.worker.record("complete", "OK", dict(equilibrium_indicator=dict(indicator=0.125)))
        self.assertIn("η = 0.125", present["message"])
        self.assertIn("Pics de contrainte non vérifiés", present["message"])

    def test_selective_continuity_is_explicit_and_reported(self):
        result = self.simulate(dict(self.request, auto_continuity=True))
        self.assertEqual(result["state"], "complete")
        self.assertEqual(result["c1_interparent_faces"], 1)
        self.assertIn("C¹ : 6", result["message"])
        self.assertEqual(self.simulate(dict(self.request, auto_continuity="false"))["state"], "failed")
        self.assertEqual(self.simulate(dict(self.request, auto_continuity=True, engine="mfem",
                                            field="polynomial-q2-c0"))["state"], "failed")
        self.assertEqual(self.solves, 1)

    def test_elapsed_time_ends_before_visualization_and_survives_restart(self):
        with patch.object(bridge, "time") as clock:
            clock.monotonic.side_effect = [105.75, 120.0]
            result = self.simulate(self.request)
        self.assertEqual(result["simulation_seconds"], 14.25)
        self.assertIn("14.25 s", result["message"])
        folder = Path(result["folder"])
        for name in ("timing.json", "receipt.json"):
            self.assertEqual(bridge.read_json(folder / name)["simulation_seconds"], 14.25)
        self.worker.start()
        self.assertEqual(self.status()["simulation_seconds"], 14.25)

    def test_h_level_is_passed_to_the_rust_solver_and_recorded(self):
        request = self.make_request(210000)
        request["analysis_h_level"] = 1
        status = self.simulate(request)
        self.assertEqual(status["analysis_h_level"], 1)
        self.assertEqual(self.solves, 1)

    def test_h_refinement_is_refused_for_external_engines(self):
        request = self.make_request(210000)
        request.update(
            engine="gismo", field="polynomial-q2-c0", analysis_h_level=1
        )
        result = self.simulate(request)
        self.assertEqual(result["state"], "failed")
        self.assertEqual(self.solves, 0)

    def status(self):
        return bridge.read_json(self.folder / bridge.STATUS)

    def test_seeded_revisions_and_engines(self):
        rng = random.Random(570)
        for i in range(50):
            req = self.make_request(rng.randrange(10000, 300000))
            req["engine"] = ("rust", "gismo", "mfem")[i % 3]
            req["field"] = "polynomial-q2-c0"
            status = self.simulate(req)
            self.assertEqual(status["state"], "complete", status)
            self.assertEqual(status["revision"], req["revision"])
            self.assertEqual(status["engine"], req["engine"])
            self.assertEqual(
                bridge.read_json(Path(status["folder"]) / "job.json"), req["job"]
            )
        self.assertEqual(self.solves, 50)

    def test_edit_during_assembly_and_reopen(self):
        old = self.request
        new = self.make_request(74000)

        def submit_while_solving():
            bridge.write_json(self.folder / bridge.REQUEST, new)
            second = bridge.Companion(self.folder, self.tools)
            self.assertFalse(second.start())
            self.assertEqual(self.status()["state"], "running")
            self.assertFalse(second.consume())

        result = self.simulate(old, submit_while_solving)
        self.assertEqual(bridge.read_json(self.folder / bridge.REQUEST), new)
        self.assertEqual(result["study_id"], old["study_id"])
        next_result = self.simulate(new)
        self.assertNotEqual(next_result["folder"], result["folder"])
        self.assertTrue(Path(result["vtu"]).is_file())
        def export(vtu, receipt, cli, destination):
            self.assertEqual(vtu, Path(next_result["vtu"]))
            self.assertEqual(receipt["study_id"], new["study_id"])
            self.assertEqual(cli, self.tools["fieldcraft-cli"])
            destination.write_bytes(b"archive")

        convert = Mock(side_effect=export)
        with patch.dict(sys.modules, {"native_fieldcraft_archive": SimpleNamespace(export_archive=convert)}), patch.object(bridge.subprocess, "Popen") as launch:
            for bad in (old, {**new, "study_id": old["study_id"]}):
                bridge.write_json(self.folder / bridge.OPEN, bridge.identity(bad))
                self.worker.consume()
                self.assertIn("refusée", self.status()["message"])
                self.assertEqual(self.status()["study_id"], new["study_id"])
                launch.assert_not_called()
            for _ in range(2):
                bridge.write_json(self.folder / bridge.OPEN, bridge.identity(new))
                self.worker.consume()
            convert.assert_called_once()
            self.assertEqual(launch.call_count, 2)
            archive = Path(self.status()["fieldcraft_archive"])
            launch.assert_called_with([str(self.tools["fieldcraft"]), str(archive)], cwd=archive.parent)
            self.assertEqual(archive.read_bytes(), b"archive")
            self.assertEqual(self.solves, 2)

    def test_reopen_upgrades_cached_display_without_solving(self):
        receipt = self.simulate(self.request)
        receipt.pop("display_version")
        bridge.write_json(self.worker.receipt, receipt)
        original = Path(receipt["vtu"])
        original.write_bytes(b"old")
        def export(run, feature, job, engine, *, output_path):
            self.assertEqual(run, original.parent)
            output_path.write_bytes(b"new")
        def archive(vtu, receipt, cli, destination):
            self.assertEqual(vtu.read_bytes(), b"new")
            destination.write_bytes(b"new project")
        with patch.dict(sys.modules, {
            "native_result_view": SimpleNamespace(export_result=export),
            "native_fieldcraft_archive": SimpleNamespace(export_archive=archive),
        }), patch.object(bridge.subprocess, "Popen"):
            self.worker.open(bridge.identity(self.request))
        self.assertEqual(original.read_bytes(), b"old")
        self.assertEqual(self.status()["display_version"], 2)
        self.assertEqual(self.solves, 1)

    def test_failed_open_preserves_solution_and_explicit_paraview_retry(self):
        result = self.simulate(self.request)
        request = bridge.identity(self.request)
        self.tools["fieldcraft"] = None
        with patch.object(bridge.subprocess, "Popen") as launch:
            for viewer in ("fieldcraft", "unknown"):
                bridge.write_json(self.folder / bridge.OPEN, {**request, "viewer": viewer})
                self.worker.consume()
                self.assertEqual(self.status()["state"], "complete")
                self.assertIn("refusée", self.status()["message"])
                launch.assert_not_called()
            bridge.write_json(self.folder / bridge.OPEN, {**request, "viewer": "paraview"})
            self.worker.consume()
            vtu = Path(result["vtu"])
            launch.assert_called_once_with([str(self.tools["paraview"]), "--data=" + str(vtu)], cwd=vtu.parent)
            self.assertEqual(self.solves, 1)

    def test_changed_sidecar_unknown_engine_and_path_refused_without_run(self):
        for req in (
            {**self.request, "uuid": "../x"},
            {**self.request, "field": "other"},
            {**self.request, "engine": "sh"},
            {**self.request, "revision": "sha256:" + "0" * 64},
        ):
            self.assertEqual(self.simulate(req)["state"], "failed")
        (sidecar,) = self.folder.glob("native-*.json")
        sidecar.write_text("{}")
        self.assertEqual(self.simulate(self.request)["state"], "failed")
        self.assertEqual(self.solves, 0)

    def test_interrupted_calculation_is_retained_as_failed_on_restart(self):
        self.worker.record(
            "running", "Assemblage en cours.", bridge.identity(self.request)
        )
        self.worker.start()
        self.assertEqual(self.status()["state"], "failed")
        self.assertEqual(bridge.read_json(self.worker.receipt)["state"], "failed")

    def test_rust_without_optional_external_engines(self):
        tools = {key: None for key in self.tools}
        tools["rust-polynomial"] = Path("rust")
        self.assertEqual(bridge.engines(tools), ["rust"])
