"""Quick checks on the material shipped with the public replay, without a solver."""

import copy
import csv
import gzip
import hashlib
from io import BytesIO
import json
from pathlib import Path
import tempfile
import unittest
from zipfile import ZipFile

from ledger import HERE, case_files, read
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


if __name__ == "__main__":
    unittest.main()
