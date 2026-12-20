"""No fallbacks, stale requests or stale displays in a linked fitted study."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import fieldcraft_study as editor  # noqa: E402
import fitted_study as live  # noqa: E402
import native_simulation_bridge as bridge  # noqa: E402
from solidcraft_compact_desktop import check_solver_profile  # noqa: E402
from package_solidcraft_plugin import fitted_form  # noqa: E402


def compact(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


class LinkedDesktop(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.folder = self.root / "companion"
        self.folder.mkdir()
        self.run = self.root / "simulation-results" / "study"
        self.run.mkdir(parents=True)
        self.source = self.run / "feature.json"
        self.job = self.run / "job.json"
        self.data = dict(
            fixed="start",
            loaded="end",
            order=6,
            young=123456.0,
            nu=0.21,
            traction=[0.25, 0.0, -3.0],
            faces=["start", "end"],
        )
        job = editor.fitted_job(self.data, self.data["faces"])
        native = dict(uuid="test-body", schema="native_feature_v1", body_digest="model")
        bridge.write_json(self.source, native)
        bridge.write_json(self.job, job)
        digest = live.sha256(self.source)
        self.sidecar = self.folder / f"native-test-body-{digest}.json"
        self.sidecar.write_bytes(self.source.read_bytes())
        self.request = dict(
            uuid=native["uuid"],
            revision="sha256:" + digest,
            job=job,
            engine="fitted-thb",
            field="recipe_fitted_thb",
            fitted_level=2,
        )
        self.ident = "sha256:" + sha256(compact(self.request)).hexdigest()
        self.request.update(study_id=self.ident)
        self.tools = {
            k: self.root / k
            for k in ("cli", "fieldcraft", "fieldcraft-cli", "rust-polynomial")
        }
        self.tools["fitted-only"] = True
        self.worker = bridge.Companion(self.folder, self.tools)

    def seal(self):
        charts = b"rational nets"
        digest = sha256(charts).hexdigest()
        (self.run / "hex.jsonl.gz").write_bytes(gzip.compress(charts))
        bridge.write_json(
            self.run / "geometry.json", dict(sha256=digest, body_digest="model")
        )
        (self.run / "solution.npz").write_bytes(b"displacements")
        view = self.run / "field.vtu"
        view.write_bytes(b"grid")
        meta = {
            k: self.request[k]
            for k in ("uuid", "study_id", "revision", "engine", "fitted_level")
        }
        meta.update(
            field="affine-corrected Q2",
            field_basis=self.request["field"],
            continuity="C0 macro traces",
            body_digest="model",
            geometry_sha256=digest,
            job_sha256=live.sha256(self.job),
            coefficients_sha256=live.sha256(self.run / "solution.npz"),
            source_vtu_sha256=live.sha256(view),
            energy_n_mm=0.1,
            reactions_n=[-1.0, 0.0, 12.0],
            free_dofs=12,
            thb_spans=7,
            hexes=2,
            jump_rms_mpa=0.02,
            relative_residual=1e-14,
        )
        output = self.run / "study.fieldcraft"
        with ZipFile(output, "w") as archive:
            archive.comment = compact(meta)
        meta.update(
            vtu=str(view),
            fieldcraft_archive=str(output),
            archive_sha256=live.sha256(output),
        )
        bridge.write_json(self.run / "fitted.json", meta)
        return meta

    def test_form_replaces_only_the_existing_command(self):
        manifest = bridge.read_json(ROOT / "plugins/solidcraft-trivariate/plugin.json")
        entries = manifest["runtime"]["entries"]
        saved = {
            e["name"]: compact(e) for e in entries if e["name"] != "simulation-solve"
        }
        fitted_form(manifest)
        self.assertEqual(len(entries), len(saved) + 1)
        for entry in entries:
            if entry["name"] in saved:
                self.assertEqual(compact(entry), saved[entry["name"]])
            else:
                props = entry["input_schema"]["properties"]
                self.assertEqual(set(props), {"target_body", "order", "fitted_level"})
                self.assertEqual(
                    (props["order"]["default"], props["fitted_level"]["default"]),
                    (6, 3),
                )

    def test_refuse_mismatched_host_and_plugin_before_installing(self):
        manifest = bridge.read_json(ROOT / "plugins/solidcraft-trivariate/plugin.json")
        package = self.root / "profile.zip"
        for fitted in (False, True):
            if fitted:
                fitted_form(manifest)
            with ZipFile(package, "w") as archive:
                archive.writestr("plugin.json", compact(manifest))
            check_solver_profile(package, fitted)
            with self.assertRaisesRegex(ValueError, "--fitted-thb"):
                check_solver_profile(package, not fitted)

    def test_refusal_never_calls_legacy_solver(self):
        self.assertEqual(bridge.engines(self.tools), ["fitted-thb"])
        self.assertEqual(bridge.engines({**self.tools, "fieldcraft-cli": None}), [])
        with (
            patch.object(bridge, "solve_native") as old,
            patch.object(
                live, "calculate", side_effect=ValueError("assembly refused")
            ) as solve,
            patch.object(bridge.subprocess, "run") as audit,
        ):

            def consume(req):
                (self.folder / bridge.REQUEST).write_bytes(compact(req))
                self.assertTrue(self.worker.consume())
                state = bridge.read_json(self.worker.receipt)
                self.assertEqual(state["state"], "failed")
                return state["message"]

            self.assertIn("changed", consume({**self.request, "fitted_level": 3}))
            req = {**self.request, "job": {**self.request["job"], "order": 4}}
            self.assertIn("changed", consume(req))
            changed = {
                **self.request,
                "engine": "rust",
                "field": "certified-polynomial-q2-c0",
            }
            del changed["study_id"]
            changed["study_id"] = "sha256:" + sha256(compact(changed)).hexdigest()
            self.assertIn("indisponible", consume(changed))
            self.assertFalse(audit.called)
            self.assertIn("assembly refused", consume(self.request))
            self.assertEqual(audit.call_count, 1)
            self.assertEqual(solve.call_count, 1)
            old.assert_not_called()

    def test_roundtrip_and_mismatches(self):
        meta = self.seal()

        def check():
            return live.verify(meta, self.source, self.job, 2, self.ident)

        self.assertEqual(check(), self.run / "study.fieldcraft")
        for name in [
            "feature.json",
            "job.json",
            "solution.npz",
            "field.vtu",
            "study.fieldcraft",
            "hex.jsonl.gz",
            "fitted.json",
        ]:
            with self.subTest(name=name):
                path = self.run / name
                before = path.read_bytes()
                if name == "hex.jsonl.gz":
                    path.write_bytes(gzip.compress(b"other nets"))
                elif name == "fitted.json":
                    bridge.write_json(path, {**meta, "fitted_level": 1})
                else:
                    path.write_bytes(before + b" ")
                with self.assertRaises(ValueError):
                    check()
                path.write_bytes(before)
        with patch.object(live, "open_editor") as show:
            live.reopen(self.run, "app", "cli", self.sidecar)
            self.sidecar.write_bytes(b"other edit")
            with self.assertRaises(ValueError):
                live.reopen(self.run, "app", "cli", self.sidecar)
            self.assertEqual(show.call_count, 1)

    def test_current_profile_requires_the_active_study_and_revision(self):
        meta = self.seal()
        receipt = dict(meta, state="complete", folder=str(self.run))
        selection = self.folder / "simulation-selection-test-body.json"
        doc = self.root / "design.sc"
        doc.touch()
        with patch.object(live, "open_editor") as show:
            bridge.write_json(self.worker.receipt, receipt)
            bridge.write_json(selection, bridge.identity(meta))
            live.open_current(self.root, doc, "app", "cli")
            self.assertEqual(
                show.call_args.kwargs, dict(document=doc, companion=self.folder)
            )
            for k in ("study_id", "revision"):
                bridge.write_json(selection, {**bridge.identity(meta), k: "changed"})
                with self.assertRaisesRegex(ValueError, "selected study changed"):
                    live.open_current(self.root, doc, "app", "cli")
            for change in (
                dict(engine="rust"),
                dict(state="running"),
                dict(state="failed"),
            ):
                bridge.write_json(self.worker.receipt, {**receipt, **change})
                with self.assertRaisesRegex(ValueError, "No completed fitted"):
                    live.open_current(self.root, doc, "app", "cli")
            self.assertEqual(show.call_count, 1)

    def test_companion_rechecks_selection_after_open_was_queued(self):
        meta = self.seal()
        selected = self.folder / "simulation-selection-test-body.json"
        wanted = bridge.identity(meta)
        bridge.write_json(
            self.worker.receipt, dict(meta, state="complete", folder=str(self.run))
        )
        with patch.object(live, "open_editor") as show:
            with self.assertRaisesRegex(ValueError, "Missing fitted"):
                self.worker.open(wanted)
            bridge.write_json(selected, {**wanted, "study_id": "new load"})
            with self.assertRaisesRegex(ValueError, "selected study changed"):
                self.worker.open(wanted)
            show.assert_not_called()
            bridge.write_json(selected, wanted)
            self.worker.open(wanted)
            show.assert_called_once()

    def test_new_view_gets_the_solved_inputs_and_a_private_copy(self):
        meta = self.seal()
        folder = self.root / "next"
        folder.mkdir()
        bridge.write_json(
            folder / "settings.json",
            dict(
                faces=["start", "end"],
                fixed="start",
                loaded="end",
                digest=live.sha256(self.source),
            ),
        )
        with (
            patch.object(editor, "BIN"),
            patch.object(editor, "new_study", return_value=folder),
            patch.object(live.subprocess, "Popen") as launch,
        ):
            live.reopen(self.run, self.tools["fieldcraft"], self.tools["cli"])
            data = bridge.read_json(folder / "settings.json")
            self.assertEqual(
                editor.fitted_job(data, data["faces"]), self.request["job"]
            )
            self.assertEqual(data["fitted_level"], 2)
            self.assertIn("L2", data["opened_result"])
            self.assertIn("Rz = 12 N", data["opened_result"])
            view = Path(launch.call_args.args[0][1])
            self.assertEqual(view.parent, folder)
            view.write_bytes(b"user save")
            self.assertEqual(
                live.sha256(Path(meta["fieldcraft_archive"])), meta["archive_sha256"]
            )

    def test_study_does_not_switch_solvers(self):
        source = self.run / "source.json"
        source.write_bytes(self.source.read_bytes())
        data = dict(self.data, digest=live.sha256(source), tree=True, fitted_level=2)
        bridge.write_json(self.run / "settings.json", data)
        with (
            patch.object(editor, "run") as kernel,
            patch.object(editor, "solve_native") as old,
        ):
            for change in (
                {"analysis_h_level": 1},
                {"auto_continuity": True},
                {"fitted_level": False},
                {"order": 5},
                {"analysis_subdivisions": 2},
            ):
                with self.assertRaises(ValueError):
                    editor.execute(self.run, {**data, **change}, "solve")
            del data["fitted_level"]
            with self.assertRaises(ValueError):
                editor.execute(self.run, data, "solve")
            kernel.assert_not_called()
            old.assert_not_called()
