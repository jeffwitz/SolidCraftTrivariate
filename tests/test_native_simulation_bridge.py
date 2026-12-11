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
            for k in ("cli", "rust-polynomial", "prepare-regular", "gismo", "mfem")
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
        view = Mock()
        with patch.dict(
            sys.modules, {"native_result_view": SimpleNamespace(open_result=view)}
        ):
            for bad in (old, {**new, "study_id": old["study_id"]}):
                bridge.write_json(self.folder / bridge.OPEN, bridge.identity(bad))
                self.worker.consume()
                self.assertEqual(self.status()["state"], "failed")
                view.assert_not_called()
            self.worker.start()
            bridge.write_json(
                self.folder / bridge.OPEN, {**bridge.identity(new), "amplification": 10}
            )
            self.worker.consume()
            view.assert_called_once_with(
                Path(next_result["vtu"]),
                amplification=10.0,
                quantity="displacement_norm_mm",
            )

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
