#!/usr/bin/env python3
"""Probe SolidCraft 0.52.0 reference behavior on direct ImportRecords."""

import copy
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "build/solidcraft-direct-records/r2-0.52.0"
OUT.mkdir(parents=True, exist_ok=True)
CLI = os.environ.get("SOLIDCRAFT_CLI", "solidcraft-cli")
GEN_PATH = Path(__file__).with_name("generate_shape_probes.py")
spec = importlib.util.spec_from_file_location("shape_probe_generator", GEN_PATH)
gen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gen)


def load_json(path):
    return json.loads(Path(path).read_text())


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def canonical_hash(value):
    payload = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def input_feature(records, body="BlindRect"):
    return {
        "type": "import", "name": "R1.3 blind pocket", "file": "r1-3.json",
        "step": "", "id": 1, "suppressed": False, "records": records,
        "body_names": [body],
    }


def add_second_pocket():
    faces = copy.deepcopy(gen.prism_faces(True))
    p = lambda x, y, z: (x, y, z)
    x0, x1, y0, y1, z0, z1, floor = 1.0, 5.0, 5.0, 9.0, 0.0, 12.0, 8.0
    old_top = faces[1]["loops"]
    outer_top = old_top[0]["points"]
    existing_hole = old_top[1]["points"]
    second_hole = [p(x0, y0, z1), p(x0, y1, z1), p(x1, y1, z1), p(x1, y0, z1)]
    faces[1] = gen.face(outer_top, [existing_hole, second_hole])
    pocket_walls = [
        gen.face([p(x0,y0,floor),p(x0,y1,floor),p(x0,y1,z1),p(x0,y0,z1)]),
        gen.face([p(x1,y0,floor),p(x1,y0,z1),p(x1,y1,z1),p(x1,y1,floor)]),
        gen.face([p(x0,y0,floor),p(x0,y0,z1),p(x1,y0,z1),p(x1,y0,floor)]),
        gen.face([p(x0,y1,floor),p(x1,y1,floor),p(x1,y1,z1),p(x0,y1,z1)]),
        gen.face([p(x0,y0,floor),p(x1,y0,floor),p(x1,y1,floor),p(x0,y1,floor)]),
    ]
    ordered_faces = faces[:6] + pocket_walls + faces[6:]
    original = gen.prism_faces
    try:
        gen.prism_faces = lambda blind, zfloor=8.0: ordered_faces
        return gen.records_for("BlindRect", True)
    finally:
        gen.prism_faces = original


def split_floor():
    faces = copy.deepcopy(gen.prism_faces(True))
    p = lambda x, y, z: (x, y, z)
    faces[8] = gen.face([p(7,5,8),p(7,5,12),p(13,5,12),p(13,5,8),p(10,5,8)])
    faces[9] = gen.face([p(13,11,8),p(13,11,12),p(7,11,12),p(7,11,8),p(10,11,8)])
    left = gen.face([p(7,5,8),p(10,5,8),p(10,11,8),p(7,11,8)])
    right = gen.face([p(10,5,8),p(13,5,8),p(13,11,8),p(10,11,8)])
    ordered_faces = faces[:10] + [left, right]
    original = gen.prism_faces
    try:
        gen.prism_faces = lambda blind, zfloor=8.0: ordered_faces
        return gen.records_for("BlindRect", True)
    finally:
        gen.prism_faces = original


def extract_feature(results, feature_id):
    rows = results if isinstance(results, list) else results.get("results", [])
    return next((x for x in rows if x.get("id") == feature_id), None)


def extract_measure(results):
    rows = results if isinstance(results, list) else results.get("results", [])
    row = next((x for x in rows if "total" in x), None)
    return row.get("total") if row else None


def run_script(name, commands, input_design=None):
    script = OUT / f"{name}.json"
    result = OUT / f"{name}.out.json"
    saved = OUT / f"{name}.sc"
    write_json(script, {"commands": commands})
    argv = [CLI, "run", str(script), "--allow-errors", "--results", "--json-out", str(result), "--validation", "each_feature"]
    if input_design:
        argv += ["--in", str(input_design)]
    proc = subprocess.run(argv, capture_output=True, text=True, check=False)
    return proc, load_json(result) if result.exists() else None, saved


def lifecycle(name, start_records, start_floor_index, changed_records):
    saved = OUT / f"{name}.sc"
    body = "BlindRect"
    commands = [
        {"command": "timeline.add", "params": {"feature": input_feature(start_records, body)}},
        {"command": "sketch.create", "params": {"name": "H1 floor sketch", "plane": {"face": [10,8,8], "body": body, "index": start_floor_index}, "project_edges": False}},
        {"command": "solid.fillet", "params": {"name": "H2 opening edge fillet", "body": body, "edges": [[7,8,12]], "radius": 0.5, "tangent_chain": False}},
        {"command": "timeline.edit", "params": {"feature": 1, "set": {"records": changed_records}}},
        {"command": "timeline.inspect", "params": {"feature": 2}},
        {"command": "timeline.inspect", "params": {"feature": 3}},
        {"command": "model.faces", "params": {"body": body}},
        {"command": "inspect.measure", "params": {"bodies": [body]}},
        {"command": "file.save_as", "params": {"path": str(saved), "format": "container"}},
    ]
    proc, result, _ = run_script(name, commands)
    h1, h2 = extract_feature(result, 2), extract_feature(result, 3)
    query = [
        {"command": "timeline.inspect", "params": {"feature": 2}},
        {"command": "timeline.inspect", "params": {"feature": 3}},
        {"command": "inspect.measure", "params": {"bodies": [body]}},
    ]
    reopen_proc, reopened, _ = run_script(f"{name}-reopen", query, saved)
    h1r, h2r = extract_feature(reopened, 2), extract_feature(reopened, 3)
    return {
        "exit_code": proc.returncode,
        "run_stderr": proc.stderr.strip(),
        "h1": {"error": h1.get("error") if h1 else None, "target_face": h1.get("definition", {}).get("plane", {}).get("anchor", {}).get("target") if h1 else None},
        "h2": {"error": h2.get("error") if h2 else None, "edge_selector": h2.get("definition", {}).get("edges") if h2 else None},
        "measure": extract_measure(result),
        "reopen_exit_code": reopen_proc.returncode,
        "reopen_h1_error": h1r.get("error") if h1r else None,
        "reopen_h2_error": h2r.get("error") if h2r else None,
        "reopen_measure": extract_measure(reopened),
        "saved": saved.exists(),
    }


def main():
    version = subprocess.check_output([CLI, "--version"], text=True).strip()
    executable = shutil.which(CLI)
    host_sha = hashlib.sha256(Path(executable).read_bytes()).hexdigest()
    base = gen.records_for("BlindRect", True)
    deeper = gen.records_for("BlindRect", True, zfloor=6.0)
    two = add_second_pocket()
    split = split_floor()
    origin_only = copy.deepcopy(base)
    origin_only["bodies"][0]["face_origin"] = list(reversed(origin_only["bodies"][0]["face_origin"]))

    scenarios = {
        "S1_depth_change": lifecycle("S1_depth_change", base, 10, deeper),
        "S2_insert_earlier_pocket": lifecycle("S2_insert_earlier_pocket", base, 10, two),
        "S3_delete_earlier_pocket": lifecycle("S3_delete_earlier_pocket", two, 15, base),
        "S4_split_target_floor": lifecycle("S4_split_target_floor", base, 10, split),
        "S7_face_origin_only": lifecycle("S7_face_origin_only", base, 10, origin_only),
    }

    # S5: reorder record arrays without changing the represented topology.
    def s5_run(label, mutated):
        commands = [
            {"command": "timeline.add", "params": {"feature": input_feature(base)}},
            {"command": "sketch.create", "params": {"name": "H1 floor sketch", "plane": {"face": [10,8,8], "body": "BlindRect", "index": 10}, "project_edges": False}},
            {"command": "solid.fillet", "params": {"name": "H2 opening edge fillet", "body": "BlindRect", "edges": [[7,8,12]], "radius": 0.5, "tangent_chain": False}},
            {"command": "timeline.edit", "params": {"feature": 1, "set": {"records": mutated}}},
            {"command": "timeline.inspect", "params": {"feature": 1}},
            {"command": "timeline.inspect", "params": {"feature": 2}},
            {"command": "timeline.inspect", "params": {"feature": 3}},
            {"command": "file.save_as", "params": {"path": str(OUT / f"{label}.sc"), "format": "container"}},
            {"command": "model.faces", "params": {"body": "BlindRect"}},
        ]
        proc, result, _ = run_script(label, commands)
        import_state = extract_feature(result, 1)
        h1_state, h2_state = extract_feature(result, 2), extract_feature(result, 3)
        results = result if isinstance(result, list) else result.get("results", [])
        edit_state = next((r for r in results if r.get("recomputed") is not None), None)
        saved = OUT / f"{label}.sc"
        query = [
            {"command": "timeline.inspect", "params": {"feature": 1}},
            {"command": "timeline.inspect", "params": {"feature": 2}},
            {"command": "timeline.inspect", "params": {"feature": 3}},
            {"command": "model.faces", "params": {"body": "BlindRect"}},
        ]
        reopen_proc, reopened, _ = run_script(f"{label}-reopen", query, saved)
        reopen_import = extract_feature(reopened, 1)
        reopen_h1, reopen_h2 = extract_feature(reopened, 2), extract_feature(reopened, 3)
        return {
            "exit_code": proc.returncode,
            "edit_recomputed": edit_state.get("recomputed") if edit_state else None,
            "import_warning": import_state.get("warning") if import_state else None,
            "h1_error": h1_state.get("error") if h1_state else None,
            "h2_error": h2_state.get("error") if h2_state else None,
            "body_faces_query_error": result.get("error", {}).get("error") if isinstance(result, dict) else None,
            "saved_invalid_state": saved.exists(),
            "reopen_exit_code": reopen_proc.returncode,
            "reopen_import_warning": reopen_import.get("warning") if reopen_import else None,
            "reopen_h1_error": reopen_h1.get("error") if reopen_h1 else None,
            "reopen_h2_error": reopen_h2.get("error") if reopen_h2 else None,
            "reopen_body_query_error": reopened.get("error", {}).get("error") if isinstance(reopened, dict) else None,
        }

    face_reordered = copy.deepcopy(base)
    brep = face_reordered["bodies"][0]["brep"]
    permutation = list(range(len(brep["faces"])))
    permutation[4], permutation[10] = permutation[10], permutation[4]
    old_to_new = {old: new for new, old in enumerate(permutation)}
    brep["faces"] = [brep["faces"][old] for old in permutation]
    for edge in brep["edges"]:
        for use in edge["uses"]:
            use["face"] = old_to_new[use["face"]]
    for shell in brep["shells"]:
        for item in shell.get("faces", []):
            item["face"] = old_to_new[item["face"]]
    face_reordered["bodies"][0]["face_origin"] = [face_reordered["bodies"][0]["face_origin"][i] for i in permutation]
    edge_reordered = copy.deepcopy(base)
    brep = edge_reordered["bodies"][0]["brep"]
    permutation = list(range(len(brep["edges"])))
    permutation[0], permutation[-1] = permutation[-1], permutation[0]
    old_to_new = {old: new for new, old in enumerate(permutation)}
    brep["edges"] = [brep["edges"][old] for old in permutation]
    for face in brep["faces"]:
        for loop in face["loops"]:
            for coedge in loop.get("edges", []):
                coedge["edge"] = old_to_new[coedge["edge"]]
    scenarios["S5_face_record_reorder"] = s5_run("S5_face_record_reorder", face_reordered)
    scenarios["S5_edge_record_reorder"] = s5_run("S5_edge_record_reorder", edge_reordered)

    # H3: the host selection state is not a saved selection-set feature.
    selection_script = [
        {"command": "timeline.add", "params": {"feature": input_feature(base)}},
        {"command": "select.set", "params": {"items": [{"type": "face", "body": "BlindRect", "index": 4}, {"type": "edge", "body": "BlindRect", "index": 17}]}},
        {"command": "selection.get", "params": {}},
        {"command": "file.save_as", "params": {"path": str(OUT / "H3_selection.sc"), "format": "container"}},
    ]
    p, selection, saved = run_script("H3_selection", selection_script)
    select_rows = selection if isinstance(selection, list) else selection.get("results", [])
    selected = next((r for r in select_rows if r.get("count") is not None), {})
    p2, reopened, _ = run_script("H3_selection_reopen", [{"command": "selection.get", "params": {}}], saved)
    reopened_rows = reopened if isinstance(reopened, list) else reopened.get("results", [])
    selection_after = next((r for r in reopened_rows if r.get("count") is not None), {})
    command_list = json.loads(subprocess.check_output([CLI, "commands", "selection"], text=True))
    scenarios["H3_selection_set"] = {
        "selection_command_count": selected.get("count"),
        "selection_after_reopen_count": selection_after.get("count"),
        "saved_selection_command_ids": [item["id"] for item in command_list],
        "exit_codes": [p.returncode, p2.returncode],
    }

    explicit_face_error = "unknown immutable import face certificate no longer exists"
    for case in ("S1_depth_change", "S2_insert_earlier_pocket", "S3_delete_earlier_pocket", "S4_split_target_floor", "S7_face_origin_only"):
        observed = scenarios[case]
        assert observed["h1"]["error"] == explicit_face_error, case
        assert observed["reopen_h1_error"] == explicit_face_error, case
    assert scenarios["S3_delete_earlier_pocket"]["h2"]["error"]
    for case in ("S1_depth_change", "S2_insert_earlier_pocket", "S4_split_target_floor", "S7_face_origin_only"):
        assert scenarios[case]["h2"]["error"] is None, case
        assert scenarios[case]["reopen_h2_error"] is None, case
    assert scenarios["S3_delete_earlier_pocket"]["reopen_h2_error"] == scenarios["S3_delete_earlier_pocket"]["h2"]["error"]
    for case in ("S1_depth_change", "S2_insert_earlier_pocket", "S3_delete_earlier_pocket", "S4_split_target_floor", "S7_face_origin_only"):
        assert scenarios[case]["saved"], case
    for case, label in (("S5_face_record_reorder", "faces out of canonical order"), ("S5_edge_record_reorder", "edges out of canonical order")):
        observed = scenarios[case]
        assert label in observed["import_warning"], case
        assert observed["body_faces_query_error"] and "no body" in observed["body_faces_query_error"], case
        assert observed["saved_invalid_state"], case
        assert label in observed["reopen_import_warning"], case
        assert observed["reopen_body_query_error"] and "no body" in observed["reopen_body_query_error"], case
    assert scenarios["H3_selection_set"]["selection_command_count"] == 2
    assert scenarios["H3_selection_set"]["selection_after_reopen_count"] == 0

    report = {
        "kind": "SolidCraft host identity probe; not a kernel design-B-rep qualification",
        "host": {"version": version, "executable": executable, "sha256": host_sha},
        "input": {
            "r1_3": "20 x 16 x 12 stock; 6 x 6 blind pocket, z=12 to z=8",
            "h1": "empty sketch attached to the pocket floor",
            "h2": "host fillet radius 0.5 mm on the original pocket opening edge at [7,8,12]",
            "face_origin": "numeric source indices only",
            "canonical_records_sha256": {
                "base_r1_3": canonical_hash(base),
                "depth_6": canonical_hash(deeper),
                "two_pockets": canonical_hash(two),
                "split_floor": canonical_hash(split),
                "face_origin_reversed": canonical_hash(origin_only),
            },
            "independent_geometry_expectations": {
                "base_r1_3": {"faces": 11, "edges": 24, "vertices": 16, "volume_mm3": "3696"},
                "depth_6": {"faces": 11, "edges": 24, "vertices": 16, "volume_mm3": "3624"},
                "two_pockets": {"faces": 16, "edges": 36, "vertices": 24, "volume_mm3": "3632"},
                "split_floor": {"faces": 12, "edges": 27, "vertices": 18, "volume_mm3": "3696"},
            },
        },
        "scenarios": scenarios,
        "interpretation": {
            "h1": "Changed ImportRecords invalidate the immutable import-face certificate. The host reports an explicit reference error in tested cases; no silent rebind was observed.",
            "h2": "The host fillet stores a point selector plus resolved face-pair reference. It survives some additions and unchanged-target edits, but refuses when the referenced face pair disappears. This is not a semantic identity mechanism.",
            "face_origin": "Changing only face_origin leaves the solid geometry unchanged but invalidates the H1 certificate; face_origin is not a persistent semantic identity.",
            "h3": "The host selection is ephemeral; no saved selection-set command is exposed by the tested CLI.",
            "s5": "The host refuses the permuted face list as non-canonical. This is a record-import limitation, not a qualified reference-lifecycle result.",
            "d6": "No owner decision made by this probe.",
        },
    }
    report_path = Path(os.environ.get("SCT_R2_REPORT", ROOT / "tests/solidcraft_direct_records/r2-identity-0.52.0.json"))
    write_json(report_path, report)
    print(json.dumps({"report": str(report_path), "scenarios": scenarios}, indent=2))


if __name__ == "__main__":
    main()
