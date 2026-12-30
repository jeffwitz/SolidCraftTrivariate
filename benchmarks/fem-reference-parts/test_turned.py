"""Guard the turned drawings, loads and matched-grid comparison without a solve."""

import csv
from hashlib import sha256
import json
from zipfile import ZipFile
from io import StringIO
from unittest import TestCase

from ledger import HERE, read, sha
from turned import FILE, model
from turned_table import table


RESULT = HERE.parents[1] / "docs/results/turned-section-work"


class TestOrientation(TestCase):
    def setUp(self):
        self.payload = read(RESULT / "record.json")
        self.base, self.turn, self.extra = self.payload["completed"]

    def test_published_inventory(self):
        text = table(self.payload)
        self.assertEqual(text, (RESULT / "measurements.csv").read_text())
        rows = list(csv.DictReader(StringIO(text)))
        self.assertEqual(len(rows), 33)
        self.assertTrue(
            all(not r["energy_Nmm"] for r in rows if r["status"] != "solved")
        )
        first, turned = [
            next(
                r
                for r in c["records"]
                if r.get("spacing") == 8 and r["resolve"] == "native_uniform"
            )
            for c in (self.base, self.turn)
        ]
        match = next(
            r
            for r in rows
            if r["angle_deg"] == "17"
            and r["family"] == "native_uniform"
            and float(r["spacing_mm"]) == 8
        )
        self.assertAlmostEqual(
            float(match["relative_to_0_pct"]),
            100 * (turned["energy"] - first["energy"]) / first["energy"],
        )

    def test_equal_but_incorrect_forces(self):
        row = next(r for r in self.turn["records"] if "force" in r)
        for key in ("force", "reaction"):
            row[key][2] *= 0.98
        with self.assertRaisesRegex(ValueError, "area"):
            table(self.payload)

    def test_missing_held_out(self):
        self.payload["completed"].pop()
        with self.assertRaisesRegex(ValueError, "orientation"):
            table(self.payload)

    def test_signed_traction_direction(self):
        row = next(r for r in self.base["records"] if "reaction" in r)
        row["force"], row["reaction"] = row["reaction"], row["force"]
        with self.assertRaisesRegex(ValueError, "area"):
            table(self.payload)

    def test_lost_ledger_entry(self):
        self.extra["records"].pop()
        with self.assertRaisesRegex(ValueError, "missing"):
            table(self.payload)

    def test_bad_aster_selection(self):
        row = next(r for r in self.base["records"] if "area" in r)
        row["area"]["TOP"] = row["area"]["BASE"]
        with self.assertRaisesRegex(ValueError, "area"):
            table(self.payload)

    def test_drawings_and_boundary_identity(self):
        with ZipFile(RESULT / "inputs.zip") as source:
            names = set()
            for item in self.payload["completed"]:
                name = f"turn_{item['angle']}".replace(".", "_")
                files = [name + ext for ext in (".sc", ".step", ".json")]
                files += ["checks.json", "surfaces.json"]
                names.update(f"{name}/{f}" for f in files)
                design, boundary, case, checks, surfaces = [
                    source.read(f"{name}/{f}") for f in files
                ]
                host, faces = json.loads(checks), json.loads(surfaces)
                self.assertEqual(json.loads(case), model(name))
                self.assertEqual(host["input_sha256"], sha(FILE))
                self.assertEqual(host["angle"], item["angle"])
                self.assertEqual(item["drawing"], sha256(design).hexdigest())
                self.assertEqual(item["drawing"], host["sha256"])
                self.assertEqual(item["host_volume"], host["volume_mm3"])
                self.assertEqual(item["step"], sha256(boundary).hexdigest())
                self.assertEqual(item["step"], faces["sha256"])
                self.assertEqual(item["areas"], faces["area"])
                self.assertLessEqual(
                    abs(faces["volume"] / item["host_volume"] - 1), 1e-6
                )
            self.assertCountEqual(names, source.namelist())
