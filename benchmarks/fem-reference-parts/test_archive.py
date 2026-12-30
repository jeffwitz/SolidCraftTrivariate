"""Quick checks on the material shipped with the public replay, without a solver."""

import copy
import csv
import gzip
import hashlib
from io import BytesIO
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from zipfile import ZipFile

from ledger import HERE, case_files, levels, read
from records import study, verify_model

PUBLISHED = HERE.parents[1] / "docs/results/public-fem-replay"


def unpacked(archive, key):
    if key in archive.namelist():
        return archive.read(key)
    return gzip.decompress(archive.read(key + ".gz"))


def json_bytes(archive, key):
    return json.loads(archive.read(key))


def sha(data):
    return hashlib.sha256(data).hexdigest()


class Packaged(unittest.TestCase):
    def test_editable_and_paired(self):
        with ZipFile(PUBLISHED / "drawings.zip") as files:
            self.assertIsNone(files.testzip())
            self.assertEqual(len(files.namelist()), len(set(files.namelist())))
            dims = list(
                csv.DictReader(files.read("dimensions.csv").decode().splitlines())
            )
            self.assertEqual(len(dims), 10)
            self.assertEqual(
                {e["drawing"] for e in dims}, set(read(HERE / "designs.json"))
            )
            for case in map(read, case_files([])):
                name = case["history"]
                study_name = f"{name}/{case['name']}"
                self.assertEqual(json_bytes(files, name + "/conditions.json"), case)
                surfaces = json_bytes(files, name + "/surfaces.json")
                self.assertEqual(
                    sha(files.read(study_name + ".step")), surfaces["sha256"]
                )
                with tempfile.TemporaryDirectory() as tmp:
                    src = Path(tmp) / (name + ".sc")
                    src.write_bytes(files.read(name + "/" + src.name))
                    study(BytesIO(files.read(study_name + ".fc")), src, case)
                    src = Path(tmp) / (name + "-edited.sc")
                    src.write_bytes(files.read("edits/" + name + "/" + src.name))
                    edited = "edits/" + study_name + "-edited.fc"
                    study(BytesIO(files.read(edited)), src, case)
                    transfer = json_bytes(files, "edits/" + name + "/transfer.json")
                    self.assertEqual(transfer["model"], "kept")
                    self.assertTrue(transfer["related"])
                    self.assertFalse(any(transfer["stale"].values()))
                    with (
                        ZipFile(BytesIO(files.read(study_name + ".fc"))) as first,
                        ZipFile(BytesIO(files.read(edited))) as second,
                    ):
                        self.assertEqual(
                            json_bytes(first, "model.json"),
                            json_bytes(second, "model.json"),
                        )
            for row in dims:
                self.check_edit(files, row)

    def check_edit(self, files, row):
        name = row["drawing"]
        placed = []
        for edit in (False, True):
            root = ("edits/" if edit else "") + name
            cad = root + "/" + name + ("-edited" if edit else "") + ".sc"
            with ZipFile(BytesIO(files.read(cad))) as sc:
                doc = json_bytes(sc, "document.json")
                self.assertTrue(doc["features"])
            native = root + "/native/"
            body = unpacked(files, native + "placed.body.json")
            timeline = json.loads(unpacked(files, native + "placed.timeline.json"))
            checks = json_bytes(files, native + "verification.json")
            self.assertEqual(len(timeline["script"]["commands"]), len(doc["features"]))
            self.assertEqual(sha(body), checks["native"]["body_sha256"])
            self.assertEqual(
                len(json.loads(body)["parents"]), checks["native"]["parents"]
            )
            self.assertEqual(checks["comparison"]["extra"], 0)
            self.assertEqual(checks["comparison"]["missing"], 0)
            if not edit:
                self.assertEqual(int(row["parents"]), checks["native"]["parents"])
            placed.append(sha(body))
        self.assertNotEqual(*placed)

    def test_archived_observations(self):
        # Rebuild the input to the *actual* summary command from the two
        # archives. It authenticates every receipt and every solver record.
        with (
            ZipFile(PUBLISHED / "drawings.zip") as cad,
            ZipFile(PUBLISHED / "observations.zip") as obs,
            tempfile.TemporaryDirectory() as work,
        ):
            hashes = json_bytes(obs, "sha256.json")
            self.assertEqual(sorted(obs.namelist()), sorted([*hashes, "sha256.json"]))
            for name, digest in hashes.items():
                self.assertEqual(sha(obs.read(name)), digest, name)
            root = Path(work)
            for case in map(read, case_files([])):
                self.restore(root, cad, obs, case)
            subprocess.run(
                [sys.executable, HERE / "summarise.py", root, root / "summary"],
                check=True,
                stdout=subprocess.PIPE,
            )
            for report in ("energy", "ledger", "increments", "lug-embedded"):
                name = report + ".csv"
                data = (root / "summary" / name).read_bytes()
                self.assertEqual(data, obs.read("tables/" + name))
                if report != "lug-embedded":
                    self.assertEqual(data, (PUBLISHED / name).read_bytes())
            saved = list(
                csv.DictReader(obs.read("saved/saved.csv").decode().splitlines())
            )
            self.assertEqual(len(saved), 20)
            self.assertEqual(
                [r["matches"] for r in saved if r["edited"] == "False"], ["True"] * 10
            )
            self.assertEqual(
                obs.read("saved/saved.csv"), (PUBLISHED / "saved.csv").read_bytes()
            )
            for key in (
                "profiles",
                "interfaces",
                "reference",
                "interior",
                "interior-sensitivity",
            ):
                self.assertEqual(
                    obs.read(f"stress/{key}.csv"),
                    (PUBLISHED / (key + ".csv")).read_bytes(),
                )

    def test_sides_and_probe_statuses(self):
        with ZipFile(PUBLISHED / "observations.zip") as obs:
            for folder, name in [
                ("stress", "address-check.json"),
                ("stored", "stored.csv"),
                ("host", "host.csv"),
                ("host", "checks.json"),
                ("tables", "loads.csv"),
                ("tables", "bore.csv"),
                ("tables", "fillet.csv"),
                ("tables", "changes.json"),
            ]:
                self.assertEqual(
                    obs.read(f"{folder}/{name}"), (PUBLISHED / name).read_bytes()
                )
            paired = json_bytes(obs, "stress/address-check.json")
            self.assertEqual(paired["addresses"], 1206)
            self.assertEqual(paired["direct"]["mismatched_stress"], 0)
            self.assertEqual(paired["direct"]["mismatched_displacement"], 0)
            self.assertGreater(paired["coordinate_only"]["different_parents"], 0)
            self.assertGreater(paired["coordinate_only"]["mismatched_stress"], 0)
            self.assertEqual(paired["coordinate_only"]["mismatched_displacement"], 0)
            measured = json_bytes(obs, "host/checks.json")
            public = read(HERE / "cases/calculix_stepped_shaft.json")
            n = len(public["iga"]) * len(public["points"])
            for track in ("stored", "host"):
                samples = list(
                    csv.DictReader(
                        obs.read(f"{track}/{track}.csv").decode().splitlines()
                    )
                )
                self.assertEqual(len(samples), n)
                self.assertEqual(
                    len(set((row["setting"], row["angle"]) for row in samples)), n
                )
                if track == "stored":
                    for key, label in (
                        ("raw_discrepancy_MPa", "analytic"),
                        ("same_input_discrepancy_MPa", "stored"),
                    ):
                        observed = [float(row[key]) for row in samples]
                        outcome = measured[label]
                        self.assertEqual(outcome["status"], "failed")
                        self.assertEqual(outcome["limit_MPa"], 0.01)
                        self.assertEqual(max(observed), outcome["maximum_MPa"])
                        self.assertEqual(
                            sum(v > 0.01 for v in observed), outcome["count_above"]
                        )
                        self.assertGreater(outcome["count_above"], 0)
                else:
                    self.assertEqual(measured["host_selected"]["status"], "passed")
                    self.assertEqual(measured["host_selected"]["count"], n)
                    self.assertLessEqual(
                        max(float(row["principal_error_MPa"]) for row in samples), 0.01
                    )
                    self.assertEqual(
                        sum(
                            row["parent_host"] != row["parent_stored"]
                            for row in samples
                        ),
                        measured["host_selected"]["different_parents"],
                    )

    def restore(self, root, cad, obs, case):
        name = case["name"]
        source = case["history"]
        for edited in (False, True):
            prefix = ("edits/" if edited else "") + source + "/"
            stem = name + ("-edited" if edited else "")
            solve = json_bytes(obs, "saved/" + stem + ".json")
            self.assertEqual(sha(cad.read(prefix + stem + ".fc")), solve["study"])
        buckets = ["tet", "plain"] if name == "abaqus_lug" else ["tet"]
        for folder in ["design", "iga"] + [
            f"{b}/{i}" for b in buckets for i in range(len(levels(case)))
        ]:
            dest = root / name / folder
            dest.mkdir(parents=True)
            prefix = f"solves/{name}/{folder}/"
            for member in ("receipt.json", "log.txt", "records.jsonl"):
                (dest / member).write_bytes(obs.read(prefix + member))
            if folder.startswith("plain/"):
                (dest / "case.json").write_bytes(obs.read(prefix + "case.json"))
            if folder in ("design", "iga"):
                for suffix in (".fc", ".step"):
                    path = name + suffix
                    (dest / path).write_bytes(cad.read(source + "/" + path))
            if folder == "design":
                (dest / (source + ".sc")).write_bytes(
                    cad.read(source + "/" + source + ".sc")
                )
                (dest / "surfaces.json").write_bytes(obs.read(prefix + "surfaces.json"))

    def test_wrong_load_face_or_units(self):
        case = read(HERE / "cases/abaqus_lug.json")
        with ZipFile(PUBLISHED / "drawings.zip") as files:
            doc = BytesIO(files.read("abaqus_lug_half/abaqus_lug.fc"))
            with ZipFile(doc) as fc:
                model = json_bytes(fc, "model.json")
        verify_model(model, case)
        for group, key, attr, value in [
            ("sets", "BORE", "geometry", model["sets"]["WALL"]["geometry"]),
            ("loads", "SYM_l0", "magnitude", 25),
            ("boundary_conditions", "SYM_b1", "values", [0.0] * 6),
            (
                "materials",
                "M",
                "elastic",
                dict(type="isotropic", young=200000, poisson=0.3),
            ),
        ]:
            changed = copy.deepcopy(model)
            changed[group][key][attr] = value
            self.assertRaises(ValueError, verify_model, changed, case)


class Publication(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unittest.mock import patch

        with patch.object(sys, "path", [str(HERE.parents[1] / "scripts"), *sys.path]):
            import check_reference_geometry as publication

        cls.publication = publication

    def test_inventory(self):
        audit = self.publication
        self.assertIn(
            PUBLISHED.parent / "turned-section-work" / "inputs.zip",
            audit.check_public_replays(),
        )

    def test_unregistered_or_lost_archive(self):
        from unittest.mock import patch

        audit = self.publication
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            known, new = root / "known.zip", root / "new.zip"
            with patch.multiple(
                audit, RESULTS=root, PUBLIC_REPLAYS={}, SPECIAL={"source": known}
            ):
                with self.assertRaisesRegex(RuntimeError, "missing archives"):
                    audit.check_public_replays()
                known.touch()
                self.assertEqual(audit.check_public_replays(), set())
                new.touch()
                with self.assertRaisesRegex(RuntimeError, "missing archives"):
                    audit.check_public_replays()

    def test_frozen_archive(self):
        import random
        import warnings

        rng = random.Random(919)
        check = self.publication.check_frozen_archive
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "assembly.zip"
            manifest = path.with_suffix(".sha256")
            for _ in range(50):
                items = [(f"{i}/face part.step", rng.randbytes(64)) for i in range(4)]
                text = "".join(f"{sha(b)}  {n}\n" for n, b in items).encode()
                manifest.write_bytes(text)
                rng.shuffle(items)

                def pack(rows):
                    with ZipFile(path, "w") as archive:
                        for name, body in rows:
                            archive.writestr(name, body)

                pack(items)
                check(path, sha(text))
                name, data = items[-1]
                for bad in (
                    items[:-1],
                    items + [("extra", b"")],
                    items[:-1] + [(name, data + b"!")],
                ):
                    pack(bad)
                    before = path.read_bytes()
                    with self.assertRaises(RuntimeError):
                        check(path, sha(text))
                    self.assertEqual(before, path.read_bytes())
                with warnings.catch_warnings():
                    warnings.filterwarnings("ignore", message="Duplicate name")
                    pack(items + items[:1])
                with self.assertRaisesRegex(RuntimeError, "duplicate"):
                    check(path, sha(text))
                pack(items)
                repeated = text + text
                manifest.write_bytes(repeated)
                with self.assertRaisesRegex(RuntimeError, "Changed frozen manifest"):
                    check(path, sha(text))
                with self.assertRaisesRegex(RuntimeError, "Duplicate manifest"):
                    check(path, sha(repeated))


if __name__ == "__main__":
    unittest.main()
