import hashlib
import json
import math
import os
import platform
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / os.environ.get("SCT_DIRECT_RECORDS_BUILD", "build/solidcraft-direct-records")


def read(name):
    return json.loads((OUT / name).read_text())


def canonical_hash(value):
    text = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(text.encode()).hexdigest()


def approx(a, b, rel=1e-10):
    assert abs(a - b) <= rel * max(1.0, abs(a), abs(b)), (a, b)


def schema_fields(filename, definition):
    schema = read(filename)[0]["output"]
    return sorted(schema["$defs"][definition]["properties"])


def main():
    results = read("shape-probes.out.json")
    assert len(results) == 23
    expected = {
        "ThroughRect": (10, 24, 16, 3408.0, 1720.0),
        "BlindRect": (11, 24, 16, 3696.0, 1600.0),
        "FullCylinder": (3, 3, 2, 300 * math.pi, 170 * math.pi),
        "BoxBore": (7, 15, 10, 4800 - 300 * math.pi, 1760 + 70 * math.pi),
    }
    result_indices = {"ThroughRect": 4, "BlindRect": 9, "FullCylinder": 14, "BoxBore": 19}
    models = {}
    for name, (nf, ne, nv, volume, area) in expected.items():
        item = results[result_indices[name]]["bodies"][0]
        assert item["closed"] is True
        assert (item["faces"], item["edges"], item["vertices"]) == (nf, ne, nv)
        approx(item["volume_mm3"], volume)
        approx(item["area_mm2"], area)
        models[name] = {
            "accepted": True,
            "closed": item["closed"],
            "faces": item["faces"],
            "edges": item["edges"],
            "vertices": item["vertices"],
            "expected_volume_mm3": volume,
            "measured_volume_mm3": item["volume_mm3"],
            "expected_area_mm2": area,
            "measured_area_mm2": item["area_mm2"],
            "host_face_types": item["face_types"],
        }

    selection = read("shape-selection-probes.out.json")
    assert not [x for x in selection if x.get("error")]
    selected = [x["items"][0] for x in selection if x.get("items")]
    assert len(selected) == sum(v[0] + v[1] for v in expected.values())
    for name, counts in expected.items():
        body = {"ThroughRect": "ThroughRect", "BlindRect": "BlindRect", "FullCylinder": "FullCylinder", "BoxBore": "BoxBore"}[name]
        faces = [x for x in selected if x["body"] == body and x["kind"] == "face"]
        edges = [x for x in selected if x["body"] == body and x["kind"] == "edge"]
        assert len(faces) == counts[0] and len(edges) == counts[1]
        assert [x["index"] for x in faces] == list(range(counts[0]))
        assert [x["index"] for x in edges] == list(range(counts[1]))
        assert all(x["name"].startswith("F") for x in faces + edges)
        models[name]["selection"] = "all face and edge indices selectable"

    reopen = read("shape-reopen.out.json")
    assert len(reopen) == 21 and not [x for x in reopen if x.get("error")]
    measure = reopen[16]
    assert measure["body_count"] == 4 and measure["total"]["open_bodies_skipped"] == 0
    script_features = [step["params"]["feature"] for step in results[22]["script"]["commands"]]
    reopened_features = [reopen[i]["definition"] for i in (3, 7, 11, 15)]
    roundtrip_hashes = {}
    for initial, reopened_feature, name in zip(script_features, reopened_features, expected):
        initial_hash = canonical_hash(initial["records"])
        reopened_hash = canonical_hash(reopened_feature["records"])
        assert initial_hash == reopened_hash
        roundtrip_hashes[name] = initial_hash
    step = read("freecad-step-readback.json")
    for name, (_, _, _, volume, area) in expected.items():
        check = step[name]
        assert check["valid"] and check["solids"] == check["shells"] == 1
        assert check["faces"] == expected[name][0] and check["edges"] == expected[name][1]
        approx(check["volume_mm3"], volume)
        approx(check["area_mm2"], area)
        models[name]["step_readback"] = check

    origin = read("face-origin-probes.out.json")
    assert len(origin) == 15
    origin_cases = {}
    for index, name, values in (
        (0, "sequential", list(range(10))),
        (5, "permuted", list(range(9, -1, -1))),
        (10, "sparse", [1001, 2003, 4007, 8011, 16001, 32003, 64007, 128021, 256019, 512009]),
    ):
        faces = origin[index + 1]["faces"]
        edges = origin[index + 2]["edges"]
        inspect = origin[index + 4]
        saved = inspect["definition"]["records"]["bodies"][0]["face_origin"]
        assert saved == values
        assert [f["name"] for f in faces] == [f"F{index // 5 + 3}:face:{i}" for i in range(10)]
        assert not any("origin" in f for f in faces)
        assert not any("origin" in e for e in edges)
        origin_cases[name] = {"accepted": True, "round_tripped": saved, "host_face_handles": [f["name"] for f in faces], "host_edge_handles": [e["name"] for e in edges]}

    refusal = (OUT / "face-origin-string-refusal.log").read_text()
    assert "expected u64" in refusal
    cube = read("cube-measure.out.json")[1]["bodies"][0]
    cube_verification = read("verification.json")
    assert cube_verification["status"] == "PASS"
    assert cube_verification["import_faces"] == cube["faces"] == 6
    assert cube_verification["import_edges"] == cube["edges"] == 12
    assert cube["vertices"] == 8 and cube["closed"]
    approx(cube["volume_mm3"], 1.0)
    approx(cube["area_mm2"], 6.0)
    models["R1.1-unit-cube"] = {
        "accepted": True,
        "closed": cube["closed"],
        "faces": cube["faces"],
        "edges": cube["edges"],
        "vertices": cube["vertices"],
        "expected_volume_mm3": 1.0,
        "measured_volume_mm3": cube["volume_mm3"],
        "expected_area_mm2": 6.0,
        "measured_area_mm2": cube["area_mm2"],
        "host_face_types": cube["face_types"],
        "selection": "baseline cube probe passed selection, undo/redo and save/reopen",
        "step_readback": "not run by the baseline cube probe",
    }

    summary = {
        "status": "PASS",
        "host_version": os.environ.get("SCT_DIRECT_RECORDS_VERSION", "0.51.2"),
        "source_revision": os.environ.get("SCT_DIRECT_RECORDS_UPSTREAM_REVISION", "unknown/not exposed"),
        "solidcraft_binary_sha256": os.environ.get("SCT_DIRECT_RECORDS_BINARY_SHA256"),
        "environment": {
            "platform": platform.platform(),
            "python": sys.version.split()[0],
            "freecad_version": read("freecad-version.json")["version"],
        },
        "cases": models,
        "face_origin": {
            "field_type": "array of u64 source-file face indices; array length equals B-rep face count",
            "values": origin_cases,
            "strings": {"accepted": False, "refusal": "invalid type: string, expected u64"},
            "semantic_identity": "not provided; host face names remain feature-local F<n>:face:<record_index>",
        },
        "host_inspection_vocabulary": {
            "model.faces": ["index", "name", "exact", "area", "centroid", "plane_normal", "point", "optional cylinder"],
            "model.edges": ["index", "name", "mid", "length", "start", "end"],
            "model.body_features": ["body", "timeline feature id", "timeline feature name"],
            "timeline.inspect": ["serialized feature definition, including face_origin"],
            "per_face_or_edge_semantic_name_field": False,
        },
        "host_schema_snapshot": {
            "model.faces.ModelFace": schema_fields("model-faces.schema.json", "ModelFace"),
            "model.edges.ModelEdge": schema_fields("model-edges.schema.json", "ModelEdge"),
            "model.body_features.BodyFeature": schema_fields("model-body-features.schema.json", "BodyFeature"),
            "timeline.inspect.FeatureInfo": schema_fields("timeline-inspect.schema.json", "FeatureInfo"),
            "runtime_imported_face_fields": sorted(read("shape-probes.out.json")[1]["faces"][0]),
            "runtime_imported_edge_fields": sorted(read("shape-probes.out.json")[2]["edges"][0]),
            "runtime_finished_sketch_present": "finished_sketch" in read("shape-probes.out.json")[1]["faces"][0],
        },
        "recompute_errors": 0,
        "save_reopen": "PASS",
        "record_hash_roundtrip": roundtrip_hashes,
        "host_step_export_and_freecad_readback": "PASS",
        "record_hashes": {
            name: canonical_hash(read(f"{filename}.records.json"))
            for name, filename in (("ThroughRect", "through_rect"), ("BlindRect", "blind_rect"))
        },
    }
    serialized = json.dumps(summary, indent=2) + "\n"
    (OUT / "vocabulary.json").write_text(serialized)
    matrix = Path(os.environ.get("SCT_DIRECT_RECORDS_MATRIX", ROOT / "tests" / "solidcraft_direct_records" / "vocabulary.json"))
    matrix.write_text(serialized)
    print(json.dumps({"status": summary["status"], "cases": {n: {"faces": d["faces"], "edges": d["edges"], "volume_mm3": d["measured_volume_mm3"]} for n, d in models.items()}, "selected_entities": len(selected), "step_readback": "PASS", "face_origin": "u64 source indices only"}, indent=2))


if __name__ == "__main__":
    main()
