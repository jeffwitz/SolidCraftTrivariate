"""Check the quarter-bend toroidal sector against closed-form measures."""

import json
import math
import os
import platform
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / os.environ.get("SCT_DIRECT_RECORDS_BUILD", "build/solidcraft-direct-records-0.52.0")
MATRIX = ROOT / "tests" / "solidcraft_direct_records" / "extended-vocabulary-0.52.0.json"


def load(name):
    return json.loads((OUT / name).read_text())


def main():
    result = load("R1.9-toroidal-sector.out.json")
    assert result[0]["warning"] is None, result[0]
    faces = next(x["faces"] for x in result if x.get("body") == "ToroidalSector" and "faces" in x)
    edges = next(x["edges"] for x in result if x.get("body") == "ToroidalSector" and "edges" in x)
    body = next(x["bodies"][0] for x in result if x.get("bodies"))
    expected_volume = 20 * math.pi**2
    expected_area = 20 * math.pi**2 + 8 * math.pi
    assert body["closed"] and (body["faces"], body["edges"], body["vertices"]) == (3, 3, 2)
    assert math.isclose(body["volume_mm3"], expected_volume, rel_tol=1e-12)
    assert math.isclose(body["area_mm2"], expected_area, rel_tol=1e-12)
    compute = next(x for x in result if "errors" in x and "features" in x)
    assert compute["errors"] == 0
    selections = load("R1.9-toroidal-sector-selections.out.json")
    assert sum(x.get("selected") == 1 for x in selections) == 6
    reopened = load("R1.9-toroidal-sector-reopen.out.json")
    reopened_body = next(x["bodies"][0] for x in reopened if x.get("bodies"))
    assert reopened_body["volume_mm3"] == body["volume_mm3"]
    assert (reopened_body["faces"], reopened_body["edges"], reopened_body["vertices"]) == (3, 3, 2)
    step = load("freecad-step-readback.json")["ToroidalSector"]
    assert step["valid"] and step["solids"] == step["shells"] == 1
    assert (step["faces"], step["edges"]) == (3, 3)
    volume_rel = abs(step["volume_mm3"] - expected_volume) / expected_volume
    area_rel = abs(step["area_mm2"] - expected_area) / expected_area
    case = {
        "accepted": True,
        "closed": True,
        "faces": 3,
        "edges": 3,
        "vertices": 2,
        "expected_volume_mm3": expected_volume,
        "host_volume_mm3": body["volume_mm3"],
        "expected_area_mm2": expected_area,
        "host_area_mm2": body["area_mm2"],
        "host_face_types": body["face_types"],
        "selection": "PASS; all 3 faces and 3 edges selected exactly once",
        "recompute_errors": compute["errors"],
        "save_reopen": "PASS; topology and volume unchanged",
        "freecad_step_readback": {
            **step,
            "volume_relative_difference": volume_rel,
            "area_relative_difference": area_rel,
            "classification": (
                "exact within 1e-9"
                if max(volume_rel, area_rel) <= 1e-9
                else "accepted with geometric change; not exact STEP transport"
            ),
        },
        "construction": "quarter-bend tube; one rational tensor-product toroidal face and two planar end caps",
    }
    data = json.loads(MATRIX.read_text())
    data["solidcraft_binary_sha256"] = subprocess.check_output(["sha256sum", "/usr/bin/solidcraft-cli"], text=True).split()[0]
    data["environment"] = {"platform": platform.platform(), "python": sys.version.split()[0], "freecad_version": load("freecad-version.json")["version"]}
    data.setdefault("cases", {})["R1.9-toroidal-sector"] = case
    MATRIX.write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps(case, indent=2))


if __name__ == "__main__":
    main()
