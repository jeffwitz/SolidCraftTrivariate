"""Fast checks, including negative tests. No solver or CAD session required."""

import copy
import csv
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

from ledger import HERE, TET, case_files, expected, guard, levels, read, rows, validate
from records import check, stage
from step_check import assignment
from summarise import agreement, changes, index


class Scope(unittest.TestCase):
    def test_inventory(self):
        names = case_files([])
        cases = list(map(read, names))
        self.assertEqual(len(names), 9)
        self.assertEqual(sum(len(expected(c, "IGA")) for c in cases), 68)
        self.assertEqual(sum(len(expected(c, TET)) for c in cases), 60)
        self.assertEqual(len(read(HERE / "cases/abaqus_lug.json")["points"]), 34)
        for part in cases:
            self.assertTrue(
                (HERE / "histories" / (part["history"] + ".json")).is_file()
            )
            self.assertEqual(len(levels(part)), 6)
        files = {f.stem for f in (HERE / "histories").glob("*.json")}
        self.assertEqual(len(files), 10)
        self.assertEqual(files, set(read(HERE / "designs.json")))
        with (HERE / "results.csv").open(newline="") as src:
            self.assertEqual(len(index(csv.DictReader(src))), 127)
        for wrong in (["hexme_bridge"] * 2, ["absent"]):
            self.assertRaises(ValueError, case_files, wrong)

    def test_generators_in_isolation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "histories").mkdir()
            shutil.copyfile(HERE / "part.py", root / "part.py")
            for script in ("build_histories", "build_cases", "build_refusals"):
                file = script + ".py"
                shutil.copyfile(HERE / file, root / file)
                subprocess.run([sys.executable, file], cwd=root, check=True)
            for family in ("histories", "cases", "refused"):

                def outputs(base):
                    return {p.name: read(p) for p in (base / family).glob("*.json")}

                self.assertEqual(outputs(root), outputs(HERE))

    def test_face_order_and_overlap(self):
        a, b = [5.0, 0, 1, 1], [5.0, 1, 0, 1]
        occt = [("left", a), ("right", b)]
        labels = ["left", "right"]
        self.assertEqual(
            assignment(occt, {3: a, 5: b}, labels, 1), {3: "left", 5: "right"}
        )
        for mesh in (
            {3: a, 5: a},
            {3: b, 5: a},
            {3: a},
            {3: a, 5: [float("nan"), 1, 0, 1]},
        ):
            self.assertRaises(ValueError, assignment, occt, mesh, labels, 1)

    def test_publication(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            dest = root / "batch"
            with self.assertRaisesRegex(RuntimeError, "aborted"):
                with stage(dest, {}, False):
                    raise RuntimeError("aborted")
            self.assertFalse(dest.exists())
            self.assertTrue(list(root.glob(".*-*/failure.json")))
            with stage(dest, {"file": "hash"}, False) as temp:
                (temp / "receipt-data").write_text("1")
            with stage(dest, {"file": "hash"}, True) as temp:
                self.assertIsNone(temp)
            with self.assertRaises(FileExistsError):
                with stage(dest, {}, False):
                    pass
            self.assertRaises(ValueError, check, dest, {"file": "other"})
            (dest / "receipt-data").write_text("2")
            self.assertRaises(ValueError, check, dest)
            self.assertRaises(OSError, guard, root, 1e15)
            self.assertRaises(ValueError, guard, root, float("nan"))
            (root / "raw").write_text('{"ok":1}\nerror\n')
            self.assertRaises(ValueError, rows, root / "raw")


class Ledger(unittest.TestCase):
    def setUp(self):
        self.case = read(HERE / "cases/hexme_bridge.json")
        self.base = dict(
            case=self.case["name"],
            step="LOAD",
            volume=1.0,
            force=[0, 0, -1],
            reaction=[0, 0, 1],
            unknowns=3,
            energy=0.25,
            umax=0.5,
            points=[
                dict(
                    at=self.case["points"][0], stress=[0.0] * 6, displacement=[0.0] * 3
                )
            ],
        )
        self.data = [dict(**self.base, method="IGA", **r) for r in self.case["iga"]]

    def test_exhaustive(self):
        validate(self.case, "IGA", self.data, 1.0)
        for bad in (
            self.data[:-1],
            self.data * 2,
            [dict(x, energy=0) for x in self.data],
            [dict(x, refused="ambiguous") for x in self.data],
        ):
            self.assertRaises(ValueError, validate, self.case, "IGA", bad, 1.0)
        for key, value in dict(
            displacement=[1, 2], stress=[0] * 5 + [float("nan")], at=[9, 9, 9]
        ).items():
            data = copy.deepcopy(self.data)
            data[-1]["points"][0][key] = value
            self.assertRaises(ValueError, validate, self.case, "IGA", data, 1.0)
        for key, value in dict(
            reaction=[0, 0, 0], umax=None, volume=0.99, unknowns=-2, points=[]
        ).items():
            data = copy.deepcopy(self.data)
            data[0][key] = value
            self.assertRaises(
                (ValueError, TypeError), validate, self.case, "IGA", data, 1.0
            )

    def test_size_exclusion(self):
        g, size = levels(self.case)[1]
        row = dict(
            case=self.case["name"],
            step="LOAD",
            method=TET,
            graded=g,
            size=size,
            volume=1,
            skipped="memory",
            unknowns=700001,
        )
        validate(self.case, TET, [row], 1, 1)
        for bad in (dict(row, unknowns=700000), dict(row, skipped="error")):
            self.assertRaises(ValueError, validate, self.case, TET, [bad], 1, 1)
        self.assertRaises(ValueError, validate, self.case, TET, [row], 1, 0)

    def test_increments_and_regressions(self):
        entry = dict(
            case="A",
            step="load",
            method="IGA",
            grid="uniform",
            size_mm=3.0,
            unknowns=6,
            strain_energy_mJ=3.0,
            status="solved",
        )
        rows = [
            entry,
            dict(entry, size_mm=2.0, strain_energy_mJ=2.0),
            dict(entry, size_mm=1.0, strain_energy_mJ=None, status="refused"),
        ]
        [compare] = list(changes(rows))
        self.assertAlmostEqual(compare["change_pct"], -100 / 3)
        self.assertEqual(compare["fine_mm"], 2.0)
        self.assertFalse(agreement(rows, rows))
        self.assertEqual(
            agreement([dict(entry, unknowns=4)], [entry])[0]["status"], "drift"
        )
        self.assertEqual(agreement([], rows)[-1]["status"], "missing")


if __name__ == "__main__":
    unittest.main()
