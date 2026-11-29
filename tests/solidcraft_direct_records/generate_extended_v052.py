"""Generate R1.13/R1.14 p-curve and tolerance probes for SolidCraft 0.52.0."""

import copy
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "build" / "solidcraft-direct-records-0.52.0"
SOURCE = json.loads((OUT / "shape-probes.json").read_text())["commands"][15]["params"]["feature"]


def write_case(case_id, mutate):
    feature = copy.deepcopy(SOURCE)
    feature["id"] = 1
    feature["name"] = case_id
    feature["records"]["bodies"][0]["name"] = case_id
    feature["body_names"] = [case_id]
    mutate(feature["records"]["bodies"][0]["brep"])
    commands = [
        {"command": "timeline.add", "params": {"feature": feature}},
        {"command": "model.faces", "params": {"body": case_id}},
        {"command": "model.edges", "params": {"body": case_id}},
        {"command": "model.body_features", "params": {"body": case_id}},
    ]
    for kind, count in (("face", 7), ("edge", 15)):
        for index in range(count):
            commands.extend([
                {"command": "select.set", "params": {"items": [{"type": kind, "body": case_id, "index": index}]}},
                {"command": "selection.get", "params": {}},
                {"command": "select.clear", "params": {}},
            ])
    commands.extend([
        {"command": "timeline.compute_all", "params": {}},
        {"command": "inspect.measure", "params": {"bodies": [case_id]}},
        {"command": "file.save_as", "params": {"path": str(OUT / f"{case_id}.sc"), "format": "container"}},
        {"command": "file.export", "params": {"bodies": [case_id], "path": str(OUT / f"{case_id}.step"), "format": "step"}},
    ])
    (OUT / f"{case_id}.json").write_text(json.dumps({"commands": commands}, indent=2) + "\n")
    reopen = [
        {"command": "model.faces", "params": {"body": case_id}},
        {"command": "model.edges", "params": {"body": case_id}},
        {"command": "model.body_features", "params": {"body": case_id}},
        {"command": "timeline.inspect", "params": {"feature": 1}},
        {"command": "inspect.measure", "params": {"bodies": [case_id]}},
    ]
    (OUT / f"{case_id}-reopen.json").write_text(json.dumps({"commands": reopen}, indent=2) + "\n")


def keep_pcurves(_brep):
    pass


def omit_pcurves(brep):
    for face in brep["faces"]:
        for loop in face["loops"]:
            for coedge in loop["edges"]:
                coedge.pop("pcurve", None)


def set_tolerance(value):
    def mutate(brep):
        brep["tolerance"] = value
        for vertex in brep["vertices"]:
            vertex["tolerance"] = value
        for edge in brep["edges"]:
            edge["tolerance"] = value
    return mutate


def main():
    cases = {
        "R1.13-pcurves-present": keep_pcurves,
        "R1.13-pcurves-omitted": omit_pcurves,
        "R1.14-tolerance-1e-9": set_tolerance(1e-9),
        "R1.14-tolerance-1e-8": set_tolerance(1e-8),
        "R1.14-tolerance-1e-6": set_tolerance(1e-6),
    }
    for case_id, mutate in cases.items():
        write_case(case_id, mutate)


if __name__ == "__main__":
    main()
