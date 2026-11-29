"""Verify the rational-quadratic and polynomial-cubic prism probes."""

import json
import math
import os
import platform
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / os.environ.get("SCT_DIRECT_RECORDS_BUILD", "build/solidcraft-direct-records-0.52.0")
MATRIX = ROOT / "tests/solidcraft_direct_records/extended-vocabulary-0.52.0.json"


def load(name):
    return json.loads((OUT / name).read_text())


def cubic_arc_length():
    points = [(5.0, 0.0), (5.0, 5.0 / 3.0), (5.0 / 3.0, 5.0), (0.0, 5.0)]

    def speed(t):
        u = 1.0 - t
        dx = 3.0 * (u*u*(points[1][0]-points[0][0]) + 2*u*t*(points[2][0]-points[1][0]) + t*t*(points[3][0]-points[2][0]))
        dy = 3.0 * (u*u*(points[1][1]-points[0][1]) + 2*u*t*(points[2][1]-points[1][1]) + t*t*(points[3][1]-points[2][1]))
        return math.hypot(dx, dy)

    n = 4096
    h = 1.0 / n
    return h * (speed(0) + speed(1) + 4*sum(speed(i*h) for i in range(1, n, 2)) + 2*sum(speed(i*h) for i in range(2, n, 2))) / 3


def verify_case(case_id, body_name, expected_volume, expected_area, construction):
    result = load(f"{case_id}.out.json")
    assert result[0]["warning"] is None, result[0]
    faces = next(x["faces"] for x in result if x.get("body") == body_name and "faces" in x)
    edges = next(x["edges"] for x in result if x.get("body") == body_name and "edges" in x)
    body = next(x["bodies"][0] for x in result if x.get("bodies"))
    assert (body["faces"], body["edges"], body["vertices"]) == (5, 9, 6)
    assert body["closed"]
    assert math.isclose(body["volume_mm3"], expected_volume, rel_tol=1e-12)
    assert math.isclose(body["area_mm2"], expected_area, rel_tol=1e-12)
    compute = next(x for x in result if "errors" in x and "features" in x)
    assert compute["errors"] == 0
    selections = load(f"{case_id}-selections.out.json")
    assert sum(x.get("selected") == 1 for x in selections) == 14
    reopened = load(f"{case_id}-reopen.out.json")
    reopened_body = next(x["bodies"][0] for x in reopened if x.get("bodies"))
    assert reopened_body["volume_mm3"] == body["volume_mm3"]
    step = load("freecad-step-readback.json")[body_name]
    assert step["valid"] and step["solids"] == step["shells"] == 1
    assert (step["faces"], step["edges"]) == (5, 9)
    assert math.isclose(step["volume_mm3"], expected_volume, rel_tol=1e-9)
    step_area_relative = abs(step["area_mm2"] - expected_area) / expected_area
    return {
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
        "freecad_step_readback": {
            **step,
            "area_relative_difference": abs(step["area_mm2"] - expected_area) / expected_area,
            "classification": "accepted with geometric change" if step_area_relative > 1e-9 else "exact within 1e-9",
        },
        "construction": construction,
    }


def main():
    quarter_circle = verify_case(
        "R1.7-rational-arc-prism", "RationalArcPrism", 75*math.pi, 120+42.5*math.pi,
        "quarter-cylinder prism; quadratic rational arc with weights 1, sqrt(1/2), 1",
    )
    arc_length = cubic_arc_length()
    cubic_area = 120 + 205/6 + 12*arc_length
    cubic = verify_case(
        "R1.8-polynomial-cubic-prism", "CubicPrism", 205.0, cubic_area,
        f"cubic polynomial Bezier extrusion; arc length by composite Simpson n=4096 ({arc_length:.15g} mm)",
    )
    data = json.loads(MATRIX.read_text())
    data["solidcraft_binary_sha256"] = subprocess.check_output(["sha256sum", "/usr/bin/solidcraft-cli"], text=True).split()[0]
    data["environment"] = {"platform": platform.platform(), "python": sys.version.split()[0], "freecad_version": load("freecad-version.json")["version"]}
    data.setdefault("cases", {})["R1.7-rational-arc-prism"] = quarter_circle
    data["cases"]["R1.8-polynomial-cubic-prism"] = cubic
    MATRIX.write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps({"R1.7": quarter_circle, "R1.8": cubic}, indent=2))


if __name__ == "__main__":
    main()
