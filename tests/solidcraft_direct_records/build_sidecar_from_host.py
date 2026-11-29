import hashlib
import json
import os
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
OUTPUT = REPOSITORY_ROOT / os.environ.get("SCT_DIRECT_RECORDS_BUILD", "build/solidcraft-direct-records")
result = json.loads((OUTPUT / "add-and-inspect.out.json").read_text())

# Read records back from SolidCraft because its canonical serialization can
# normalize integer-valued floating-point fields.
records_v1 = result[4]["definition"]["records"]
records_v2 = result[25]["script"]["commands"][0]["params"]["feature"]["records"]


def records_sha256(records):
    canonical = json.dumps(records, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode()).hexdigest()


def sidecar_mapping(records, records_hash):
    brep = records["bodies"][0]["brep"]
    assert len(brep["faces"]) == 6
    assert len(brep["edges"]) == 12
    face_names = ["bottom", "top", "front", "back", "left", "right"]
    faces = [
        {
            "operation_id": "probe-feature",
            "role": "stock-face",
            "sketch_entity_id": f"box-{face_names[index]}",
            "record_face_index": index,
        }
        for index in range(len(brep["faces"]))
    ]
    edges = [
        {
            "operation_id": "probe-feature",
            "role": "stock-edge",
            "sketch_entity_id": f"box-edge-{index}",
            "record_edge_index": index,
        }
        for index in range(len(brep["edges"]))
    ]
    return {
        "schema": "sct-probe-design-topology-map-v1",
        "host_feature_id": 1,
        "records_sha256": records_hash,
        "faces": faces,
        "edges": edges,
    }


for filename, records in (("sidecar.json", records_v1), ("sidecar-v2.json", records_v2)):
    digest = records_sha256(records)
    (OUTPUT / filename).write_text(json.dumps(sidecar_mapping(records, digest), indent=2) + "\n")
