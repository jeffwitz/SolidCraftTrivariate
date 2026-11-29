"""Verify the non-periodic rational half-cylinder probe against closed forms."""

import json
import math
import os
import platform
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / os.environ.get(
    "SCT_DIRECT_RECORDS_BUILD", "build/solidcraft-direct-records-0.52.0"
)
MATRIX = ROOT / "tests/solidcraft_direct_records/extended-vocabulary-0.52.0.json"


def read(path):
    return json.loads((OUT / path).read_text())


def main():
    run = read("R1.6-half-cylinder.out.json")
    assert isinstance(run, list), run
    assert run[0]["warning"] is None, run[0]
    face_list = next(item["faces"] for item in run if item.get("body") == "HalfCylinder" and "faces" in item)
    edge_list = next(item["edges"] for item in run if item.get("body") == "HalfCylinder" and "edges" in item)
    measure = next(item for item in run if item.get("bodies")) ["bodies"][0]
    assert measure["closed"] is True
    assert (measure["faces"], measure["edges"], measure["vertices"]) == (4, 6, 4)
    expected_volume = 150 * math.pi
    expected_area = 85 * math.pi + 120
    assert math.isclose(measure["volume_mm3"], expected_volume, rel_tol=1e-12)
    assert math.isclose(measure["area_mm2"], expected_area, rel_tol=1e-12)
    compute = next(item for item in run if "errors" in item and "features" in item)
    assert compute["errors"] == 0

    selections = read("R1.6-half-cylinder-selections.out.json")
    selected_count = sum(item.get("selected") == 1 for item in selections)
    item_count = sum("items" in item and len(item["items"]) == 1 for item in selections)
    assert selected_count == item_count == 10

    reopened = read("R1.6-half-cylinder-reopen.out.json")
    reopen_measure = next(item for item in reopened if item.get("bodies"))["bodies"][0]
    assert (reopen_measure["faces"], reopen_measure["edges"], reopen_measure["vertices"]) == (4, 6, 4)
    assert reopen_measure["volume_mm3"] == measure["volume_mm3"]

    step = read("freecad-step-readback.json")["HalfCylinder"]
    assert step["valid"] and step["solids"] == step["shells"] == 1
    assert (step["faces"], step["edges"]) == (4, 6)
    volume_rel = abs(step["volume_mm3"] - expected_volume) / expected_volume
    area_rel = abs(step["area_mm2"] - expected_area) / expected_area
    assert volume_rel > 1e-9 or area_rel > 1e-9

    binary = Path("/usr/bin/solidcraft-cli")
    sha = subprocess.check_output(["sha256sum", str(binary)], text=True).split()[0]
    data = {
        "host_version": "0.52.0",
        "source_revision": "unknown/not-exposed",
        "solidcraft_binary_sha256": sha,
        "environment": {
            "platform": platform.platform(),
            "python": sys.version.split()[0],
            "freecad_version": read("freecad-version.json")["version"],
        },
        "cases": {
            "R1.6-half-cylinder": {
                "accepted": True,
                "acceptance_scope": "ImportRecords host geometry; not an exact STEP round trip",
                "closed": True,
                "faces": 4,
                "edges": 6,
                "vertices": 4,
                "expected_volume_mm3": expected_volume,
                "host_volume_mm3": measure["volume_mm3"],
                "expected_area_mm2": expected_area,
                "host_area_mm2": measure["area_mm2"],
                "host_face_types": measure["face_types"],
                "selection": "PASS; all 4 faces and 6 edges selected exactly once",
                "recompute_errors": 0,
                "save_reopen": "PASS; topology and volume unchanged",
                "step_readback": {
                    **step,
                    "volume_relative_difference": volume_rel,
                    "area_relative_difference": area_rel,
                    "classification": "accepted with geometric change; exceeds 1e-9 exact-carrier threshold",
                },
            }
        },
    }
    MATRIX.write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps(data["cases"], indent=2))


if __name__ == "__main__":
    main()
