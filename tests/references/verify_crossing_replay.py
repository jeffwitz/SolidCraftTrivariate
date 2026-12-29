"""Regression gate for the archived paired spline sweeps, rebuilt from sketches."""

import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
import zipfile

from compare_mixed_separated import ARCHIVE, compare, extract


def replay(kernel):
    check = unittest.TestCase()
    expected = json.loads((ARCHIVE.parents[1] / "mixed-separated-field.json").read_text())
    check.assertEqual(hashlib.sha256(ARCHIVE.read_bytes()).hexdigest(), expected["archive_sha256"])
    with zipfile.ZipFile(ARCHIVE) as archive:
        edits = json.loads(archive.read("feature.json"))
        job = json.loads(archive.read("job.json"))
    del edits["body"]
    with tempfile.TemporaryDirectory() as work:
        source = Path(work) / "sketches.json"
        for name in ("rounded", "plain"):
            for depth in ("40", "48"):
                edits["edits"][0]["request"]["depth"]["numerator"] = depth
                source.write_text(json.dumps(edits))
                model = extract(kernel, source, "partial")
                for grid in ("uniform", "local"):
                    result = compare(model, job, grid == "local")
                    label = f"{name}, depth {depth}, {grid}"
                    check.assertLess(result["imbalance"], 1e-8, label)
                    for space in ("shared", "separated"):
                        actual = result[space]
                        check.assertLess(actual["relative_residual"], 1e-8, label)
                        check.assertGreater(actual["strain_energy_n_mm"], 0, label)
                        if depth == "40":
                            # Only the original job has a frozen mechanical baseline.
                            old = expected[name][grid][space]
                            check.assertEqual(actual["free_dofs"], old["free_dofs"], label)
                            check.assertAlmostEqual(
                                actual["strain_energy_n_mm"], old["strain_energy_n_mm"],
                                delta=1e-8, msg=label,
                            )
                    print(label, result["separated"])
            edits["edits"].pop()


if __name__ == "__main__":
    replay(Path(sys.argv[1]).resolve())
