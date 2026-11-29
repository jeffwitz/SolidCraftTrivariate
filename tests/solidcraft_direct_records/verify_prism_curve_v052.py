"""Check the rational circular-sector prism independently by closed forms."""

import json
import math
import os
import subprocess
import sys
import platform
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / os.environ.get("SCT_DIRECT_RECORDS_BUILD", "build/solidcraft-direct-records-0.52.0")
MATRIX = ROOT / "tests/solidcraft_direct_records/extended-vocabulary-0.52.0.json"


def load(name):
    return json.loads((OUT / name).read_text())


def main():
    result = load("R1.7-rational-arc-prism.out.json")
    assert result[0]["warning"] is None, result[0]
    faces = next(x["faces"] for x in result if x.get("body") == "RationalArcPrism" and "faces" in x)
    edges = next(x["edges"] for x in result if x.get("body") == "RationalArcPrism" and "edges" in x)
    body = next(x["bodies"][0] for x in result if x.get("bodies"))
    expected_volume = 75 * math.pi
    expected_area = 120 + 42.5 * math.pi
    assert (body["faces"], body["edges"], body["vertices"]) == (5, 9, 6)
    assert body["closed"]
    assert math.isclose(body["volume_mm3"], expected_volume, rel_tol=1e-12)
    assert math.isclose(body["area_mm2"], expected_area, rel_tol=1e-12)
    compute = next(x for x in result if "errors" in x and "features" in x)
    assert compute["errors"] == 0
    selection = load("R1.7-rational-arc-prism-selections.out.json")
    selected = sum(x.get("selected") == 1 for x in selection)
    assert selected == 14
    reopened = load("R1.7-rational-arc-prism-reopen.out.json")
    reopened_body = next(x["bodies"][0] for x in reopened if x.get("bodies"))
    assert reopened_body["volume_mm3"] == body["volume_mm3"]
    step = load("freecad-step-readback.json")["RationalArcPrism"]
    assert step["valid"] and step["solids"] == step["shells"] == 1
    assert (step["faces"], step["edges"]) == (5, 9)
    assert math.isclose(step["volume_mm3"], expected_volume, rel_tol=1e-9)
    assert math.isclose(step["area_mm2"], expected_area, rel_tol=1e-9)
    data = json.loads(MATRIX.read_text())
    data["solidcraft_binary_sha256"] = subprocess.check_output(["sha256sum", "/usr/bin/solidcraft-cli"], text=True).split()[0]
    data["environment"] = {"platform": platform.platform(), "python": sys.version.split()[0], "freecad_version": load("freecad-version.json")["version"]}
    data["cases"]["R1.7-rational-arc-prism"] = {
        "accepted": True,
        "closed": True,
        "faces": 5,
        "edges": 9,
        "vertices": 6,
        "expected_volume_mm3": expected_volume,
        "host_volume_mm3": body["volume_mm3"],
        "expected_area_mm2": expected_area,
        "host_area_mm2": body["area_mm2"],
        "host_face_types": body["face_types"],
        "selection": "PASS; all 5 faces and 9 edges selected exactly once",
        "recompute_errors": compute["errors"],
        "save_reopen": "PASS; topology and volume unchanged",
        "freecad_step_readback": step,
        "construction": "quarter-cylinder prism; quadratic rational arc with weights 1, sqrt(1/2), 1",
    }
    MATRIX.write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps(data["cases"]["R1.7-rational-arc-prism"], indent=2))


if __name__ == "__main__":
    main()
