#!/usr/bin/env python3
"""Probe a planner-built connected L stock with a native blind pocket.

Usage: python3 connected_l_profile.py WORKSPACE KERNEL_CLI

WORKSPACE must contain empty.sc, dist/, dry.out.json and stage/ prepared by
the existing headless plugin build script. The script never writes outside
WORKSPACE except its own source file in this isolated worktree.
"""

import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/headless_plugin"))
import runop

runop.NW = sys.argv[1]
NW = Path(runop.NW)
KERNEL = sys.argv[2]


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def result_value(row):
    value = row.get("result") if isinstance(row, dict) else None
    if isinstance(value, str):
        try:
            value = json.loads(value)
        except json.JSONDecodeError:
            return None
    return value if isinstance(value, dict) else None


def plugin_reports(rows):
    return [value for row in rows if (value := result_value(row)) is not None]


def native_sidecar(report):
    reference_path = NW / "companion" / f"trivariate-model-{report['feature_id']}.json"
    reference = json.loads(reference_path.read_text())
    revision = reference["revision"].removeprefix("sha256:")
    path = NW / "companion" / f"native-{reference['uuid']}-{revision}.json"
    raw = path.read_bytes()
    return path, raw, json.loads(raw)


def parent_raw_bytes(raw_sidecar, parent_id):
    text = raw_sidecar.decode("utf-8")
    marker = '"parents"'
    key = text.index(marker)
    start = text.index("[", key) + 1
    decoder = json.JSONDecoder()
    cursor = start
    while cursor < len(text):
        while cursor < len(text) and text[cursor] in " \t\r\n,":
            cursor += 1
        if cursor >= len(text) or text[cursor] == "]":
            break
        item_start = cursor
        item, item_end = decoder.raw_decode(text, cursor)
        if item.get("id") == parent_id:
            return text[item_start:item_end].encode("utf-8")
        cursor = item_end
    raise AssertionError(f"parent {parent_id!r} missing from native sidecar")


def audit_document(document, label):
    output = NW / f"{label}-audit.json"
    process = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/check_native_feature_document.py"),
            str(document),
            "--companion",
            str(NW / "companion"),
            "--kernel",
            KERNEL,
            "--json",
            str(output),
        ],
        text=True,
        capture_output=True,
        env=dict(os.environ, XDG_DATA_HOME=str(NW / "xdg"), SOLIDCRAFT_SETTINGS_DIR=str(NW / "settings")),
    )
    require(process.returncode == 0, f"{label} native audit failed: {(process.stdout + process.stderr)[-1000:]}")
    return json.loads(output.read_text())


def export_native_step(report, destination):
    sidecar, _, _ = native_sidecar(report)
    process = subprocess.run([KERNEL, "audit-native-feature", str(sidecar), str(destination)], text=True, capture_output=True)
    require(process.returncode == 0, f"native STEP export failed: {(process.stdout + process.stderr)[-1000:]}")
    audit = json.loads(process.stdout)
    require(audit.get("definition_reproduces_body") is True, f"native STEP source did not reproduce its body: {audit}")
    data = Path(destination).read_text()
    require("MANIFOLD_SOLID_BREP(" in data and "CLOSED_SHELL(" in data, "native STEP is not a closed solid")
    return audit, data


def audit_occt(step_path):
    freecadcmd = shutil.which("freecadcmd")
    if freecadcmd is None:
        return {"status": "not_run", "reason": "freecadcmd unavailable"}
    profile = NW / "freecad-profile"
    profile.mkdir(exist_ok=True)
    output = NW / "connected-l-step-occt.json"
    macro = ROOT / "scripts/headless_plugin/audit_step_occt.FCMacro"
    process = subprocess.run(
        [freecadcmd, "--console", "--user-cfg", str(profile / "user.cfg"), "--system-cfg", str(profile / "system.cfg"), str(macro)],
        text=True,
        capture_output=True,
        timeout=120,
        env=dict(os.environ, SCT_STEP_AUDIT_INPUT=str(step_path), SCT_STEP_AUDIT_OUTPUT=str(output)),
    )
    require(process.returncode == 0 and output.exists(), f"OCCT STEP audit failed: {(process.stdout + process.stderr)[-1000:]}")
    result = json.loads(output.read_text())
    require(result.get("solids") == 1 and result.get("is_valid") and result.get("is_closed"), f"OCCT rejected native STEP: {result}")
    return result


def diagnose_freecad_bounds(step_path):
    freecadcmd = shutil.which("freecadcmd")
    if freecadcmd is None:
        return {"status": "not_run", "reason": "freecadcmd unavailable"}
    profile = NW / "freecad-bbox-profile"
    profile.mkdir(exist_ok=True)
    output = NW / "connected-l-step-bounds.json"
    macro = ROOT / "scripts/headless_plugin/step_bbox_freecad.FCMacro"
    process = subprocess.run(
        [freecadcmd, "--console", "--user-cfg", str(profile / "user.cfg"), "--system-cfg", str(profile / "system.cfg"), str(macro)],
        text=True,
        capture_output=True,
        timeout=120,
        env=dict(os.environ, SCT_STEP_AUDIT_INPUT=str(step_path), SCT_STEP_BBOX_OUTPUT=str(output)),
    )
    require(process.returncode == 0 and output.exists(), f"FreeCAD bounding-box diagnostic failed: {(process.stdout + process.stderr)[-1000:]}")
    result = json.loads(output.read_text())
    if Path(step_path).name == "connected-l-pocket-native.step":
        require(result["shape_bound_box"][3] > 16.0, f"expected conservative BoundBox witness was not reproduced: {result}")
        require(result["shape_optimal_no_triangulation"][3] <= 15.000001, f"optimal bound exceeds stock extent: {result}")
        require(
            len(result["faces_with_default_xmax_over_15"]) == 1
            and result["faces_with_default_xmax_over_15"][0]["optimal_bound_box"][3] <= 15.000001,
            f"a surface with an oversized default bound was not contained by its optimal bound: {result}",
        )
    return result


def body_measure(rows):
    for row in rows:
        if isinstance(row, dict) and isinstance(row.get("bodies"), list):
            require(len(row["bodies"]) == 1, f"expected one body: {row['bodies']}")
            return row["bodies"][0]
    raise AssertionError("inspect.measure result missing")


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


rc, _, inspected, error = runop.run(
    str(NW / "empty.sc"),
    None,
    [{"command": "plugin.inspect", "params": {"path": str(NW / "stage/solidcraft-trivariate")}}],
    "connected-l-plugin-inspect",
    install=False,
)
require(rc == 0 and inspected, f"plugin inspect failed: {error}")
runop.APPROVAL = inspected[0]["approval"]

stock = NW / "connected-l-stock.sc"
pocket_doc = NW / "connected-l-side-pocket.sc"
stock_steps = [
    {"command": "sketch.create", "params": {"plane": "XY", "name": "Connected L prism"}},
    {
        "command": "sketch.line",
        "params": {"points": [[0, 0], [15, 0], [15, 5], [10, 5], [10, 10], [0, 10]], "closed": True},
    },
    {"command": "sketch.finish", "params": {}},
    runop.plugin("extrude", {"height_mm": 10, "source_feature_id": 1, "operation": "new"}),
    {"command": "inspect.measure", "params": {}},
]
rc, stock_seconds, stock_rows, error = runop.run(
    str(NW / "empty.sc"), str(stock), stock_steps, "connected-l-stock"
)
require(rc == 0, f"native ring-planner L extrusion failed: {error}")
stock_report = next(
    (report for report in plugin_reports(stock_rows) if report.get("body_status") == "native"), None
)
require(stock_report is not None, "native extrusion report missing")
require(stock_report.get("planner") == "rings", f"expected native ring planner: {stock_report}")
require(abs(body_measure(stock_rows)["volume_mm3"] - 1250.0) < 1e-8, "L stock volume differs from exact area-times-height")
_, stock_sidecar_bytes, stock_sidecar = native_sidecar(stock_report)
stock_body = stock_sidecar["body"]
require(len(stock_body["parents"]) == 2, f"ring planner did not produce two parents: {stock_body['parents']}")
require(len(stock_body["interfaces"]) == 1, "L stock must have one exact side interface")
interface = stock_body["interfaces"][0]
unit = [[[0, 1], [1, 1]], [[0, 1], [1, 1]]]
require(any(domain != unit for domain in [interface["first"]["domain"], interface["second"]["domain"]]), "planner interface was not partial")
stock_audit = audit_document(stock, "connected-l-stock")
stock_digest = sha256(stock)

# The full-sized arm needs a knot in the target tangent direction at the
# partial interface endpoint. This records the current, explicit limit.
core_circle = [
    {"command": "sketch.create", "params": {"plane": {"face": [5, 5, 10]}, "name": "Core pocket probe"}},
    {"command": "sketch.circle.center", "params": {"center": [5, 5], "radius": 1}},
    {"command": "sketch.finish", "params": {}},
    {"command": "timeline.export_script", "params": {}},
]
rc, _, core_sketch, error = runop.run(str(stock), None, core_circle, "connected-l-core-sketch")
require(rc == 0, f"core pocket sketch failed: {error}")
script = next(row["script"] for row in core_sketch if isinstance(row, dict) and "script" in row)
core_sketch_id = [
    command["params"]["feature"]["id"]
    for command in script["commands"]
    if command["command"] == "timeline.add"
    and command["params"].get("feature", {}).get("type") == "sketch"
][-1]
core_cut = core_circle[:3] + [
    runop.plugin("extrude", {"source_feature_id": core_sketch_id, "operation": "cut", "height_mm": 2})
]
rc, core_seconds, _, core_error = runop.run(
    str(stock), str(NW / "connected-l-core-refusal.sc"), core_cut, "connected-l-core-refusal"
)
require(rc != 0 and "connected_blind_pocket_target_not_single_span_prism" in str(core_error), f"unexpected core-target outcome: {core_error}")
require(sha256(stock) == stock_digest, "refused core-target pocket changed the saved source document")

# Pocket the one-span side arm through the real host sketch/face route. The
# other, multi-span parent is the exact byte-preservation witness.
side_circle = [
    {
        "command": "sketch.create",
        "params": {"plane": {"face": [12.5, 2.5, 10]}, "name": "Side-arm pocket"},
    },
    {"command": "sketch.circle.center", "params": {"center": [12.5, 2.5], "radius": 1}},
    {"command": "sketch.finish", "params": {}},
    {"command": "timeline.export_script", "params": {}},
]
rc, _, side_sketch, error = runop.run(str(stock), None, side_circle, "connected-l-side-sketch")
require(rc == 0, f"side-arm pocket sketch failed: {error}")
side_script = next(row["script"] for row in side_sketch if isinstance(row, dict) and "script" in row)
side_sketch_id = [
    command["params"]["feature"]["id"]
    for command in side_script["commands"]
    if command["command"] == "timeline.add"
    and command["params"].get("feature", {}).get("type") == "sketch"
][-1]
side_steps = side_circle[:3] + [
    runop.plugin("extrude", {"source_feature_id": side_sketch_id, "operation": "cut", "height_mm": 2}),
    {"command": "inspect.measure", "params": {}},
]
rc, pocket_seconds, pocket_rows, error = runop.run(
    str(stock), str(pocket_doc), side_steps, "connected-l-side-pocket"
)
require(rc == 0, f"native finite-depth connected pocket failed: {error}")
pocket_report = next(
    (report for report in plugin_reports(pocket_rows) if report.get("operation") == "blind_pocket"), None
)
require(pocket_report is not None, "native blind-pocket report missing")
require(pocket_report.get("body_status") == "native", f"body left native kernel: {pocket_report}")
require(pocket_report.get("construction") == "CompactCoons", f"compact construction not selected: {pocket_report}")
require(pocket_report.get("parents") == 6, f"expected two-parent stock plus four net parents: {pocket_report}")
require(pocket_report.get("partition_change") == "local_replacement", f"not a local replacement: {pocket_report}")
require(abs(body_measure(pocket_rows)["volume_mm3"] - (1250.0 - 2 * 3.141592653589793)) < 1e-8, "pocket volume differs from cylinder oracle")

_, result_sidecar_bytes, result_sidecar = native_sidecar(pocket_report)
result_body = result_sidecar["body"]
require(len(result_body["parents"]) == 6, "persisted connected result has wrong parent count")
target_id = pocket_report["target_parent"]
source_neighbors = [parent for parent in stock_body["parents"] if parent["id"] != target_id]
require(len(source_neighbors) == 1, f"expected exactly one untouched source neighbor, target={target_id}")
neighbor_id = source_neighbors[0]["id"]
neighbor_before = parent_raw_bytes(stock_sidecar_bytes, neighbor_id)
neighbor_after = parent_raw_bytes(result_sidecar_bytes, neighbor_id)
require(neighbor_before == neighbor_after, f"untouched neighbor {neighbor_id} serialized bytes changed")
require(target_id not in {parent["id"] for parent in result_body["parents"]}, "replaced target parent unexpectedly remains")
result_audit = audit_document(pocket_doc, "connected-l-pocket")
native_step_path = NW / "connected-l-pocket-native.step"
kernel_export_audit, native_step = export_native_step(pocket_report, native_step_path)
occt_audit = audit_occt(native_step_path)
bbox_diagnostic = diagnose_freecad_bounds(native_step_path)
if occt_audit.get("status") != "not_run":
    host_volume = body_measure(pocket_rows)["volume_mm3"]
    require(abs(occt_audit["volume_mm3"] - host_volume) / host_volume < 2e-8, f"OCCT STEP volume differs from host measurement: {occt_audit}")

summary = {
    "source_sha": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
    "stock_body_status": stock_report["body_status"],
    "planner": stock_report["planner"],
    "stock_volume_mm3": body_measure(stock_rows)["volume_mm3"],
    "stock_parent_ids": [parent["id"] for parent in stock_body["parents"]],
    "stock_parent_shapes": {parent["id"]: parent["shape"] for parent in stock_body["parents"]},
    "partial_interface": interface,
    "core_target_refusal": core_error,
    "core_refusal_seconds": core_seconds,
    "pocket_report": pocket_report,
    "pocket_volume_mm3": body_measure(pocket_rows)["volume_mm3"],
    "stock_host_bbox_mm": body_measure(stock_rows)["bbox"],
    "pocket_host_bbox_mm": body_measure(pocket_rows)["bbox"],
    "neighbor_parent_id": neighbor_id,
    "neighbor_parent_serialized_bytes": len(neighbor_before),
    "neighbor_parent_sha256_before": hashlib.sha256(neighbor_before).hexdigest(),
    "neighbor_parent_sha256_after": hashlib.sha256(neighbor_after).hexdigest(),
    "neighbor_parent_exact_bytes_unchanged": True,
    "stock_audit": stock_audit,
    "pocket_audit": result_audit,
    "kernel_step_audit": kernel_export_audit,
    "native_step_sha256": sha256(native_step_path),
    "native_step_bytes": len(native_step.encode("utf-8")),
    "occt_step_audit": occt_audit,
    "freecad_bbox_diagnostic": bbox_diagnostic,
    "occt_bbox_differs_from_displayed_bbox": bool(
        occt_audit.get("status") != "not_run"
        and occt_audit.get("bbox_mm") != [
            body_measure(pocket_rows)["bbox"]["min"][0],
            body_measure(pocket_rows)["bbox"]["min"][1],
            body_measure(pocket_rows)["bbox"]["min"][2],
            body_measure(pocket_rows)["bbox"]["max"][0],
            body_measure(pocket_rows)["bbox"]["max"][1],
            body_measure(pocket_rows)["bbox"]["max"][2],
        ]
    ),
    "stock_seconds": stock_seconds,
    "pocket_seconds": pocket_seconds,
    "stock_document_sha256": stock_digest,
    "pocket_document_sha256": sha256(pocket_doc),
}
(NW / "connected-l-pocket-acceptance.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2), flush=True)
