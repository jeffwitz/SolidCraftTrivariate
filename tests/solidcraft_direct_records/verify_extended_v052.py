"""Verify R1.13/R1.14 host probes without deriving expectations from them."""

import json
import hashlib
import platform
import sys
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "build" / "solidcraft-direct-records-0.52.0"
MATRIX = ROOT / "tests" / "solidcraft_direct_records" / "extended-vocabulary-0.52.0.json"


def load(name):
    return json.loads((OUT / name).read_text())


def accepted(case_id):
    result = load(f"{case_id}.out.json")
    assert isinstance(result, list), (case_id, result)
    face_result = next(x for x in result if isinstance(x, dict) and x.get("body") == case_id and "faces" in x)
    edge_result = next(x for x in result if isinstance(x, dict) and x.get("body") == case_id and "edges" in x)
    measure = next(
        x for x in result
        if isinstance(x, dict) and x.get("total", {}).get("area_mm2") is not None
    )
    faces, edges = face_result, edge_result
    assert faces["body"] == edges["body"] == case_id
    body = measure["bodies"][0]
    assert body["closed"] and body["faces"] == len(faces["faces"])
    assert body["edges"] == len(edges["edges"])
    reopened = load(f"{case_id}-reopen.out.json")
    assert reopened[0]["body"] == case_id
    assert reopened[1]["body"] == case_id
    reopened_measure = reopened[4]["bodies"][0]
    assert reopened_measure["closed"] == body["closed"]
    assert reopened_measure["volume_mm3"] == body["volume_mm3"]
    selected = sum(x.get("selected") == 1 for x in result if isinstance(x, dict))
    selected_entities = sum(x.get("count") == 1 for x in result if isinstance(x, dict) and "items" in x)
    assert selected == selected_entities == body["faces"] + body["edges"], (case_id, selected, selected_entities)
    compute = next(x for x in result if isinstance(x, dict) and "errors" in x and "features" in x)
    assert compute["errors"] == 0
    step = load("freecad-step-readback.json")[case_id]
    assert step["valid"] and step["solids"] == step["shells"] == 1
    assert step["faces"] == body["faces"] and step["edges"] == body["edges"]
    assert abs(step["volume_mm3"] - body["volume_mm3"]) <= 1e-9 * body["volume_mm3"]
    return {
        "accepted": True,
        "closed": body["closed"],
        "faces": body["faces"],
        "edges": body["edges"],
        "vertices": body["vertices"],
        "volume_mm3": body["volume_mm3"],
        "area_mm2": body["area_mm2"],
        "host_face_types": body["face_types"],
        "save_reopen": "PASS; topology and volume unchanged",
        "selection": f"PASS; {selected} faces/edges selected exactly once",
        "recompute_errors": compute["errors"],
        "freecad_step_readback": step,
    }


def main():
    cases = {
        "R1.13-pcurves-present": accepted("R1.13-pcurves-present"),
        "R1.14-tolerance-1e-9": accepted("R1.14-tolerance-1e-9"),
        "R1.14-tolerance-1e-8": accepted("R1.14-tolerance-1e-8"),
        "R1.14-tolerance-1e-6": accepted("R1.14-tolerance-1e-6"),
    }
    refusal = load("R1.13-pcurves-omitted.out.json")
    assert refusal["error"]["step"] == 1
    assert "missing field `pcurve`" in refusal["error"]["error"]
    cases["R1.13-pcurves-omitted"] = {
        "accepted": False,
        "refusal_stage": "timeline.add input decoding",
        "refusal": refusal["error"]["error"],
    }
    data = {
        "host_version": "0.52.0",
        "source_revision": "unknown/not-exposed",
        "solidcraft_binary_sha256": subprocess.check_output(
            ["sha256sum", "/usr/bin/solidcraft-cli"], text=True
        ).split()[0],
        "environment": {
            "platform": platform.platform(),
            "python": sys.version.split()[0],
            "freecad_version": load("freecad-version.json")["version"],
        },
        "cases": cases,
        "independent_oracle": "R1.5 analytic formula from test_analytic_oracle.py; 4800-300*pi mm3 and 1760+70*pi mm2",
    }
    MATRIX.write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps({case: {"accepted": result["accepted"], "volume_mm3": result.get("volume_mm3"), "faces": result.get("faces"), "edges": result.get("edges")} for case, result in cases.items()}, indent=2))


if __name__ == "__main__":
    main()
