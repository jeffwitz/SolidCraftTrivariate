import hashlib
import json
import os
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
OUTPUT = REPOSITORY_ROOT / os.environ.get("SCT_DIRECT_RECORDS_BUILD", "build/solidcraft-direct-records")
commands = json.loads((OUTPUT / "add-and-inspect.json").read_text())["commands"]
result = json.loads((OUTPUT / "add-and-inspect.out.json").read_text())
reopened = json.loads((OUTPUT / "reopen-query.out.json").read_text())
assert len(commands) == len(result) == 26
assert len(reopened) == 9


def records_sha256(records):
    canonical = json.dumps(records, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode()).hexdigest()


records = json.loads((OUTPUT / "records.json").read_text())
records_v2 = json.loads((OUTPUT / "records-v2.json").read_text())
sidecar = json.loads((OUTPUT / "sidecar.json").read_text())
sidecar_v2 = json.loads((OUTPUT / "sidecar-v2.json").read_text())
brep = records["bodies"][0]["brep"]
assert len(brep["faces"]) == 6
assert len(brep["edges"]) == 12
assert len(brep["vertices"]) == 8
assert brep["regions"] == [{"shells": [0], "void": False}, {"shells": [0], "void": False}]
assert len(brep["shells"]) == 1 and len(brep["shells"][0]["faces"]) == 6
assert all(len(edge["uses"]) == 2 for edge in brep["edges"])
assert sidecar["host_feature_id"] == sidecar_v2["host_feature_id"] == 1
host_records = result[4]["definition"]["records"]
host_records_v2 = result[25]["script"]["commands"][0]["params"]["feature"]["records"]
assert sidecar["records_sha256"] == records_sha256(host_records)
assert sidecar_v2["records_sha256"] == records_sha256(host_records_v2)
assert records_v2["bodies"][0]["brep"]["regions"] == brep["regions"]

# The direct ImportRecords insertion yields exact host faces and edges.
assert result[0] == {"error": None, "feature": 1, "name": "Probe direct records", "warning": None}
faces0, edges0 = result[1]["faces"], result[2]["edges"]
assert [(face["index"], face["name"], face["exact"]) for face in faces0] == [
    (index, f"F1:face:{index}", True) for index in range(6)
]
assert [edge["index"] for edge in edges0] == list(range(12))
assert result[3]["bodies"] == [{"body": "ProbeBody", "features": [{"id": 1, "name": "Probe direct records"}]}]
assert sidecar["faces"][1]["record_face_index"] == 1
assert sidecar["faces"][1]["sketch_entity_id"] == "box-top"
assert result[6]["items"][0]["kind"] == "face"
assert result[6]["items"][0]["name"] == "F1:face:1"
assert result[6]["items"][0]["name_exact"] is True
assert sidecar["edges"][5]["record_edge_index"] == 5
assert result[9]["items"][0]["name"] == "F1:face:1|F1:face:5"
assert result[10] == {"errors": 0, "features": 1}

# Editing the records doubles the geometry while preserving the tested topology names.
faces1, edges1 = result[13]["faces"], result[14]["edges"]
assert [(face["index"], face["name"], face["exact"]) for face in faces1] == [
    (index, f"F1:face:{index}", True) for index in range(6)
]
assert all(face["area"] == 4.0 for face in faces1)
assert [edge["length"] for edge in edges1] == [2.0] * 12
assert result[16]["items"][0]["area_mm2"] == 4.0
assert result[19]["items"][0]["length_mm"] == 2.0
assert result[20]["undone"] == "Edit Feature"
assert all(face["area"] == 1.0 for face in result[21]["faces"])
assert result[22]["redone"] == "Edit Feature"
assert all(face["area"] == 4.0 for face in result[23]["faces"])

# Reopening the saved design keeps its record indices, host names and selections.
assert [(face["index"], face["name"], face["exact"]) for face in reopened[0]["faces"]] == [
    (index, f"F1:face:{index}", True) for index in range(6)
]
assert all(face["area"] == 4.0 for face in reopened[0]["faces"])
assert [edge["index"] for edge in reopened[1]["edges"]] == list(range(12))
assert [edge["length"] for edge in reopened[1]["edges"]] == [2.0] * 12
assert reopened[4]["items"][0]["name"] == "F1:face:1"
assert reopened[7]["items"][0]["name"] == "F1:face:1|F1:face:5"
reopened_feature = reopened[8]["script"]["commands"][0]["params"]["feature"]
assert reopened_feature["id"] == 1
assert records_sha256(reopened_feature["records"]) == sidecar_v2["records_sha256"]

summary = {
    "status": "PASS",
    "host_feature_id": 1,
    "import_faces": len(faces0),
    "import_edges": len(edges0),
    "closed_shell_edges_with_two_uses": len(brep["edges"]),
    "host_face_identity": "canonical record index verified in this cube probe",
    "host_edge_identity": "canonical record index verified in this cube probe",
    "compute_all_errors": result[10]["errors"],
    "undo_redo": "PASS",
    "save_reopen": "PASS",
    "records_sha256_v1": sidecar["records_sha256"],
    "records_sha256_v2": sidecar_v2["records_sha256"],
}
(OUTPUT / "verification.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
