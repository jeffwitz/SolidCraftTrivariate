"""The offline test reuses solver receipts. It never simulates mechanics."""

import copy
import csv
import hashlib
from io import BytesIO
import json
from pathlib import Path
import random
from subprocess import CompletedProcess
import sys
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

import cli_study
from ledger import HERE, case_files, read
from saved_studies import comparison, dispatch
from summarise import index

REPORT = HERE.parents[1] / "docs/results/public-fem-replay"


def opening(path, name):
    return dict(
        path=str(path),
        design=name,
        mismatched=[],
        stale=dict(mesh_bodies=[], references=[], sets=[], seeds=[]),
    )


def archive(path, name, bad_hash=False):
    doc = BytesIO()
    with ZipFile(doc, "w") as drawing:
        drawing.writestr(
            "document.json", json.dumps(dict(name="Titre " + Path(name).stem))
        )
    data = doc.getvalue()
    digest = hashlib.sha256(data).hexdigest()
    design = dict(
        path=name, sha256="" if bad_hash else digest, embedded="geometry/" + name
    )
    with ZipFile(path, "w") as z:
        z.writestr("fieldcraft.json", json.dumps(dict(geometry=dict(design=design))))
        z.writestr(design["embedded"], data)
        step = dict(name=Path(name).stem, method=dict(type="iga"))
        z.writestr("model.json", json.dumps(dict(steps=[step])))


class CommandReplay(unittest.TestCase):
    def test_isolated_commands(self):
        rng = random.Random(115031)
        with tempfile.TemporaryDirectory() as work:
            for i in range(50):
                name = f"Pièce {i} ({rng.randrange(10**7)})"
                src = Path(work) / ("étude " + str(i) + ".fc")
                archive(src, name + ".sc")
                side = src.with_name(name + ".sc")
                side.write_bytes(b"other revision")
                original = src.read_bytes()

                def command(argv, cwd, **kwargs):
                    self.assertEqual(argv[1:3], ["run", "--results"])
                    self.assertNotEqual(cwd, src.parent)
                    self.assertEqual(
                        {f.name for f in cwd.iterdir()}, {src.name, "commands.json"}
                    )
                    local = cwd / src.name
                    self.assertEqual(local.read_bytes(), original)
                    self.assertEqual(
                        read(argv[-1]),
                        [
                            dict(command="file.open", params=dict(path=str(local))),
                            dict(command="solve.run", params={}),
                        ],
                    )
                    reply = dict(step=name, method="iga", strain_energy=1)
                    result = dict(steps=[dict(step=name, summary=reply)])
                    return CompletedProcess(
                        argv, 0, json.dumps([opening(local, "Titre " + name), result])
                    )

                with patch("cli_study.subprocess.run", side_effect=command):
                    reply = cli_study.solve(Path(sys.executable), src)
                self.assertEqual(reply["steps"][0]["step"], name)
                self.assertEqual(src.read_bytes(), original)
                self.assertEqual(side.read_bytes(), b"other revision")

    def test_transport(self):
        with (HERE / "results.csv").open(newline="") as src:
            baseline = index(csv.DictReader(src))
        with (
            tempfile.TemporaryDirectory() as dest,
            ZipFile(REPORT / "drawings.zip") as designs,
            ZipFile(REPORT / "observations.zip") as observations,
        ):
            for case in map(read, case_files([])):
                for edited in (False, True):
                    stem = case["name"] + ("-edited" if edited else "")
                    receipt = json.loads(observations.read("saved/" + stem + ".json"))

                    def command(argv, **kwargs):
                        path = Path(read(argv[-1])[0]["params"]["path"])
                        with ZipFile(BytesIO(path.read_bytes())) as z:
                            record = json.loads(z.read("fieldcraft.json"))["geometry"][
                                "design"
                            ]
                            with ZipFile(BytesIO(z.read(record["embedded"]))) as doc:
                                title = json.loads(doc.read("document.json"))["name"]
                        output = [opening(path, title), receipt["reply"]]
                        return CompletedProcess(argv, 0, json.dumps(output))

                    with patch("cli_study.subprocess.run", side_effect=command):
                        repeated = dispatch(
                            Path(sys.executable), case, designs, dest, edited, cli=True
                        )
                    for k in ("study", "volume", "reply"):
                        self.assertEqual(repeated[k], receipt[k], stem)
                    for row in comparison(
                        case, repeated["reply"], baseline, repeated["volume"], edited
                    ):
                        self.assertIs(row["matches"], None if edited else True)
                    defective = copy.deepcopy(repeated["reply"])
                    defective["steps"][0]["summary"]["reaction_total"][0] = float("nan")
                    with self.assertRaises(ValueError):
                        list(
                            comparison(
                                case, defective, baseline, repeated["volume"], edited
                            )
                        )

    def test_no_external_source_or_unverified_data(self):
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch("cli_study.subprocess.run") as run,
        ):
            src = Path(tmp) / "case.fc"
            for name in (
                "../part.sc",
                "/other/part.sc",
                r"path\part.sc",
                "piece.step",
                "piece.sc",
            ):
                archive(src, name, bad_hash=name == "piece.sc")
                with self.assertRaises(ValueError):
                    cli_study.solve(Path(sys.executable), src)
            run.assert_not_called()
            archive(src, "piece.sc")
            run.return_value = CompletedProcess([], 3, "[]", "rejected step")
            with self.assertRaisesRegex(RuntimeError, "rejected step"):
                cli_study.solve(Path(sys.executable), src)

    def test_bad_replies(self):
        src = Path("case.fc")
        loaded = opening(src, "piece")
        summary = dict(step="load", method="iga", strain_energy=1)
        result = dict(steps=[dict(step="load", summary=summary)])
        with self.assertRaisesRegex(ValueError, "step list"):
            cli_study.decode(
                json.dumps([loaded, result]), src, "piece", ["load", "missing"]
            )
        for k, v in (
            ("stale", dict(loaded["stale"], sets=["lost"])),
            ("stale", {}),
            ("design", "other"),
            ("path", "other.fc"),
            ("mismatched", ["part"]),
        ):
            with self.assertRaises(ValueError):
                cli_study.decode(
                    json.dumps([dict(loaded, **{k: v}), result]), src, "piece", ["load"]
                )
        for raw in (
            [loaded],
            [loaded, dict(steps=[])],
            {"results": [loaded], "error": "failed"},
        ):
            with self.assertRaises(ValueError):
                cli_study.decode(json.dumps(raw), src, "piece", ["load"])
        for k, v in (
            ("method", "fem"),
            ("step", "other"),
            ("strain_energy", 0),
            ("strain_energy", True),
            ("strain_energy", float("nan")),
        ):
            bad = copy.deepcopy(result)
            bad["steps"][0]["summary"][k] = v
            with self.assertRaises(ValueError):
                cli_study.decode(json.dumps([loaded, bad]), src, "piece", ["load"])
