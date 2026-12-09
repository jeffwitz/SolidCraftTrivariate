"""S4.4 headless SolidCraft route for a native circular blind pocket.

Usage: python3 blind_pocket.py WORKSPACE KERNEL_CLI
Create WORKSPACE/empty.sc first and build the plugin package with
scripts/headless_plugin/build.sh WORKSPACE. The script creates an extrusion
through the ring planner, adds a finite-depth pocket, checks undo/redo and
save/reopen, audits the native sidecar and reads the exact embedded split-edge
STEP with OCCT. All documents and plugin data stay inside WORKSPACE.
"""

import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import runop

runop.NW = sys.argv[1]
NW = Path(runop.NW)
KERNEL = sys.argv[2]
ROOT = Path(__file__).resolve().parents[2]
from runop import plugin, run

H = 5.25  # A non-integral height routes the stock through the ring planner.
WIDTH = 8.0
INITIAL_DEPTH = 1.5
REPLACED_DEPTH = 2.0
RADIUS = 1.0
RIM_FILLET = RADIUS / 16.0
CENTRE = [4.0, 4.0]
EXPECTED_STOCK_VOLUME = WIDTH * WIDTH * H
EXPECTED_INITIAL_VOLUME = EXPECTED_STOCK_VOLUME - math.pi * RADIUS**2 * INITIAL_DEPTH
EXPECTED_POCKET_VOLUME = EXPECTED_STOCK_VOLUME - math.pi * RADIUS**2 * REPLACED_DEPTH


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def parse_result(value):
    if isinstance(value, str):
        try:
            value = json.loads(value)
        except json.JSONDecodeError:
            return None
    return value if isinstance(value, dict) else None


def report_for(results, operation):
    return next((report for report in plugin_reports(results) if report.get("operation") == operation), None)


def plugin_reports(results):
    reports = []
    for row in results:
        if isinstance(row, dict):
            report = parse_result(row.get("result"))
            if report:
                reports.append(report)
    return reports


def body_measure(results):
    for row in results:
        if isinstance(row, dict) and isinstance(row.get("bodies"), list):
            bodies = row["bodies"]
            require(len(bodies) == 1, f"expected one body, got {len(bodies)}")
            body = bodies[0]
            require(body.get("closed") is True, "host-imported body is not closed")
            return body
    raise AssertionError("inspect.measure result missing")


def volume_in(doc, name):
    rc, _, results, error = run(doc, None, [{"command": "inspect.measure", "params": {}}], name)
    require(rc == 0, f"measure {name} failed: {error}")
    return body_measure(results)["volume_mm3"]


def native_report(results):
    for report in plugin_reports(results):
        if report.get("body_status") == "native" or report.get("kernel") == "trivariate":
            return report
    raise AssertionError("native plugin report missing")


def circular_cap_edges(doc, centre, radius, z, name):
    rc, _, measured, error = run(doc, None, [{"command": "inspect.measure", "params": {}}], name + "-measure")
    require(rc == 0, f"could not measure body before edge selection: {error}")
    body = body_measure(measured)
    rc, _, results, error = run(
        doc,
        None,
        [{"command": "model.edges", "params": {"body": body["name"]}}],
        name + "-edges",
    )
    require(rc == 0, f"could not enumerate cap edges: {error}")
    selected = []
    for edge in results[-1]["edges"]:
        points = [edge.get("start"), edge.get("end"), edge.get("mid")]
        if any(point is None for point in points):
            continue
        on_cap = all(abs(point[2] - z) < 1e-6 for point in points)
        endpoints_on_circle = all(
            abs(math.hypot(point[0] - centre[0], point[1] - centre[1]) - radius) < 1e-4
            for point in points[:2]
        )
        chord = math.dist(points[0][:2], points[1][:2])
        is_curved = edge.get("length", chord) > chord + 1e-4
        # SolidCraft reports a tessellated point for `mid`; it is suitable for
        # cap-plane membership but may lie outside the exact circle envelope.
        if on_cap and endpoints_on_circle and is_curved:
            selected.append({"type": "edge", "body": body["name"], "index": edge["index"]})
    return selected, body["name"]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def audit_native_document(doc, name):
    audit = NW / f"{name}-native-audit.json"
    process = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/check_native_feature_document.py"),
            str(doc),
            "--companion",
            str(NW / "companion"),
            "--kernel",
            KERNEL,
            "--json",
            str(audit),
        ],
        capture_output=True,
        text=True,
    )
    require(process.returncode == 0, f"native feature audit failed for {name}: {(process.stdout + process.stderr)[-800:]}")
    return json.loads(audit.read_text())


def require_pocket_then_cap_audit(audit, label):
    bodies = audit.get("bodies", [])
    require(len(bodies) == 1, f"{label} audit must report one native body: {audit}")
    operations = bodies[0].get("operations", [])
    pocket_index = next(
        (i for i, operation in enumerate(operations) if operation.startswith("blind_pocket ")),
        None,
    )
    cap_index = next(
        (i for i, operation in enumerate(operations) if operation.startswith("cap_treatment ")),
        None,
    )
    require(
        pocket_index is not None and cap_index is not None and pocket_index < cap_index,
        f"{label} sidecar audit must report blind_pocket before its cap_treatment: {operations}",
    )


def embedded_native_step(doc, destination):
    request = {
        "commands": [
            {"command": "model.body_features", "params": {}},
            {"command": "timeline.export_script", "params": {}},
        ]
    }
    env = dict(os.environ, XDG_DATA_HOME=str(NW / "xdg"), SOLIDCRAFT_SETTINGS_DIR=str(NW / "settings"))
    process = subprocess.run(
        ["solidcraft-cli", "run", "-", "--in", str(doc), "--results"],
        input=json.dumps(request),
        text=True,
        capture_output=True,
        env=env,
    )
    require(process.returncode == 0, f"could not read native import: {process.stderr[-500:]}")
    result = json.loads(process.stdout)
    bodies = result[0]["bodies"]
    require(len(bodies) == 1, f"expected one final body, got {len(bodies)}")
    timeline = result[1]
    features = {
        command["params"]["feature"]["id"]: command["params"]["feature"]
        for command in timeline["script"]["commands"]
        if command["command"] == "timeline.add"
    }
    [source] = bodies[0]["features"][-1:]
    step = features[source["id"]].get("step")
    require(isinstance(step, str) and "DATA;" in step, "final import has no embedded STEP")
    Path(destination).write_text(step)
    return step


def audit_occt(step_path):
    freecadcmd = shutil.which("freecadcmd")
    require(freecadcmd is not None, "freecadcmd is required for the independent STEP audit")
    profile = NW / "freecad-profile"
    profile.mkdir(exist_ok=True)
    output = NW / "occt-audit.json"
    macro = ROOT / "scripts/headless_plugin/audit_step_occt.FCMacro"
    env = dict(os.environ, SCT_STEP_AUDIT_INPUT=str(step_path), SCT_STEP_AUDIT_OUTPUT=str(output))
    process = subprocess.run(
        [freecadcmd, "--console", "--user-cfg", str(profile / "user.cfg"), "--system-cfg", str(profile / "system.cfg"), str(macro)],
        capture_output=True,
        text=True,
        timeout=120,
        env=env,
    )
    require(process.returncode == 0 and output.exists(), f"OCCT STEP audit failed: {(process.stdout + process.stderr)[-800:]}")
    audit = json.loads(output.read_text())
    require(audit.get("solids") == 1 and audit.get("is_valid") and audit.get("is_closed"), f"invalid OCCT solid: {audit}")
    return audit


rc, _, inspected, error = run(
    str(NW / "empty.sc"),
    None,
    [{"command": "plugin.inspect", "params": {"path": str(NW / "stage/solidcraft-trivariate")}}],
    "blind-pocket-inspect",
    install=False,
)
require(rc == 0 and inspected, f"could not inspect staged plugin: {error}")
runop.APPROVAL = inspected[0]["approval"]

stock_doc = NW / "blind-stock.sc"
initial_pocket_doc = NW / "blind-pocket-initial.sc"
fillet_doc = NW / "blind-pocket-fillet.sc"
replaced_doc = NW / "blind-pocket-replaced.sc"
direct_doc = NW / "blind-pocket-direct.sc"
stock_steps = [
    {"command": "sketch.create", "params": {"plane": "XY", "name": "Blind pocket stock"}},
    {"command": "sketch.rectangle.two_point", "params": {"p0": [0, 0], "p1": [WIDTH, WIDTH]}},
    {"command": "sketch.finish", "params": {}},
    plugin("extrude", {"height_mm": H, "source_feature_id": 1, "operation": "new"}),
]
rc, _, stock_results, error = run(str(NW / "empty.sc"), str(stock_doc), stock_steps, "blind-pocket-stock")
require(rc == 0, f"planner extrusion failed: {error}")
stock_report = native_report(stock_results)
require(
    stock_report.get("planner") == "rings"
    and stock_report.get("kernel") == "trivariate"
    and stock_report.get("body_status") == "native"
    and stock_report.get("operand_schema") == "native_feature_ref_v1",
    f"stock was not made by the native ring planner: {stock_report}",
)
rc, _, stock_measure_results, error = run(
    str(stock_doc), None, [{"command": "inspect.measure", "params": {}}], "blind-pocket-stock-measure"
)
require(rc == 0, f"could not measure planner extrusion: {error}")
stock_body = body_measure(stock_measure_results)
require(abs(stock_body["volume_mm3"] - EXPECTED_STOCK_VOLUME) < 1e-8, "stock volume differs from the rectangle oracle")
stock_audit = audit_native_document(stock_doc, "blind-stock")

# Resolve the planner-created cap through a host face selection, then repeat
# the exact same sketch command when adding the native pocket.
circle_sketch = [
    {"command": "sketch.create", "params": {"plane": {"face": [CENTRE[0], CENTRE[1], H]}, "name": "Blind pocket profile"}},
    {"command": "sketch.circle.center", "params": {"center": CENTRE, "radius": RADIUS}},
    {"command": "sketch.finish", "params": {}},
    {"command": "timeline.export_script", "params": {}},
]
rc, _, probe, error = run(str(stock_doc), None, circle_sketch, "blind-pocket-sketch-probe")
require(rc == 0, f"could not resolve attached sketch: {error}")
sketch_ids = [
    command["params"]["feature"]["id"]
    for command in probe[-1]["script"]["commands"]
    if command["command"] == "timeline.add" and command["params"].get("feature", {}).get("type") == "sketch"
]
require(bool(sketch_ids), "attached sketch feature id missing")
sketch_id = sketch_ids[-1]

steps = circle_sketch[:3] + [
    plugin("extrude", {"source_feature_id": sketch_id, "operation": "cut", "height_mm": INITIAL_DEPTH}),
    {"command": "inspect.measure", "params": {}},
    {"command": "edit.undo", "params": {}},
    {"command": "inspect.measure", "params": {}},
    {"command": "edit.redo", "params": {}},
    {"command": "inspect.measure", "params": {}},
]
rc, _, pocket_results, error = run(str(stock_doc), str(initial_pocket_doc), steps, "blind-pocket-create")
require(rc == 0, f"native blind pocket failed: {error}")
report = report_for(pocket_results, "blind_pocket")
require(report is not None, "native blind-pocket report missing")
require(report.get("kernel") == "trivariate" and report.get("body_status") == "native", f"body left native kernel: {report}")
require(report.get("edit_engine") == "native_topology_edit", f"unexpected edit engine: {report}")
require(report.get("construction") == "CompactCoons" and report.get("parents") == 5, f"planner witness did not choose the compact five-parent result: {report}")
require(report.get("identity") in ("bound", "kept"), f"pocket edit duplicated its native sidecar identity: {report}")
volumes = [row["bodies"][0]["volume_mm3"] for row in pocket_results if isinstance(row, dict) and row.get("bodies")]
require(len(volumes) == 3, f"undo/redo did not produce three volume observations: {volumes}")
require(abs(volumes[0] - EXPECTED_INITIAL_VOLUME) < 1e-5, f"initial pocket volume differs from analytic oracle: {volumes[0]}")
require(abs(volumes[1] - EXPECTED_STOCK_VOLUME) < 1e-8, f"undo did not restore the stock: {volumes}")
require(abs(volumes[2] - EXPECTED_INITIAL_VOLUME) < 1e-5, f"redo did not restore the pocket: {volumes}")

# Treat the opening, then replace the depth from the original sketch. The
# depth replacement must replay the later native fillet from the same source.
opening_edges, body_name = circular_cap_edges(
    str(initial_pocket_doc), CENTRE, RADIUS, H, "blind-pocket-rim"
)
require(opening_edges, "the pocket opening has no selectable cap edge chain")
rc, _, fillet_results, error = run(
    str(initial_pocket_doc),
    str(fillet_doc),
    [plugin("fillet", {"selection": opening_edges, "radius_mm": RIM_FILLET})],
    "blind-pocket-opening-fillet",
)
require(rc == 0, f"native pocket opening fillet failed: {error}")
fillet_report = native_report(fillet_results)
require(fillet_report.get("kernel") == "trivariate" and fillet_report.get("body_status") == "native", f"opening fillet left the native kernel: {fillet_report}")
require(fillet_report.get("edit_engine") == "native_parent_edit", f"opening fillet did not use the native editor: {fillet_report}")
fillet_volume = volume_in(str(fillet_doc), "blind-pocket-fillet-measure")
require(fillet_volume < EXPECTED_INITIAL_VOLUME, "opening fillet did not remove material")
opening_fillet_removed = EXPECTED_INITIAL_VOLUME - fillet_volume
EXPECTED_FINAL_VOLUME = EXPECTED_POCKET_VOLUME - opening_fillet_removed

rc, _, current_measure, error = run(
    str(fillet_doc), None, [{"command": "inspect.measure", "params": {}}], "blind-pocket-current-body"
)
require(rc == 0, f"could not resolve current native body: {error}")
current_body_name = body_measure(current_measure)["name"]
replace_steps = [
    plugin(
        "extrude",
        {
            "source_feature_id": sketch_id,
            "operation": "cut",
            "height_mm": REPLACED_DEPTH,
            "target_body": {"type": "body", "name": current_body_name},
        },
    ),
    {"command": "inspect.measure", "params": {}},
    {"command": "edit.undo", "params": {}},
    {"command": "inspect.measure", "params": {}},
    {"command": "edit.redo", "params": {}},
    {"command": "inspect.measure", "params": {}},
]
rc, _, replacement_results, error = run(
    str(fillet_doc), str(replaced_doc), replace_steps, "blind-pocket-depth-replacement"
)
require(rc == 0, f"native pocket depth replacement failed: {error}")
replacement_report = report_for(replacement_results, "blind_pocket")
require(replacement_report is not None, "pocket depth replacement report missing")
require(replacement_report.get("treatment") == "replaced", f"depth change did not replace the earlier pocket: {replacement_report}")
require(replacement_report.get("construction") == "CompactCoons" and replacement_report.get("parents") == 5, f"replacement did not reselect the compact construction: {replacement_report}")
require(replacement_report.get("kernel") == "trivariate" and replacement_report.get("body_status") == "native", f"depth replacement left the native kernel: {replacement_report}")
require(replacement_report.get("native_edits") == 2, f"later opening fillet was not retained: {replacement_report}")
require(replacement_report.get("identity") == report.get("identity"), f"depth replacement changed native sidecar identity state: {replacement_report}")
require(replacement_report.get("identity") != "duplicated", f"depth replacement duplicated the native sidecar: {replacement_report}")
require(replacement_report.get("uuid") == report.get("uuid"), "depth replacement changed the native sidecar UUID")
require(replacement_report.get("parents") == report.get("parents"), "depth replacement changed the persistent parent count")
require(replacement_report.get("target_parent") == report.get("target_parent"), "depth replacement changed the resolved pocket support parent")
replacement_volumes = [row["bodies"][0]["volume_mm3"] for row in replacement_results if isinstance(row, dict) and row.get("bodies")]
require(len(replacement_volumes) == 3, f"depth replacement undo/redo snapshots missing: {replacement_volumes}")
require(abs(replacement_volumes[0] - EXPECTED_FINAL_VOLUME) < 1e-5, f"replacement pocket and opening fillet volume differs from oracle: {replacement_volumes}")
require(abs(replacement_volumes[1] - fillet_volume) < 1e-8, f"undo did not restore the shallower filleted pocket: {replacement_volumes}")
require(abs(replacement_volumes[2] - EXPECTED_FINAL_VOLUME) < 1e-5, f"redo did not restore the deeper pocket: {replacement_volumes}")

# Independent direct construction with the same d2 request and opening fillet
# must reproduce the replayed state exactly in its native STEP DATA section.
direct_steps = circle_sketch[:3] + [
    plugin("extrude", {"source_feature_id": sketch_id, "operation": "cut", "height_mm": REPLACED_DEPTH})
]
rc, _, direct_results, error = run(str(stock_doc), str(direct_doc), direct_steps, "blind-pocket-direct-depth")
require(rc == 0, f"direct pocket construction at replacement depth failed: {error}")
direct_report = report_for(direct_results, "blind_pocket")
require(direct_report is not None and direct_report.get("construction") == "CompactCoons", f"direct depth did not use the compact pocket: {direct_report}")
direct_edges, _ = circular_cap_edges(str(direct_doc), CENTRE, RADIUS, H, "blind-pocket-direct-rim")
rc, _, direct_fillet_results, error = run(
    str(direct_doc),
    str(NW / "blind-pocket-direct-fillet.sc"),
    [plugin("fillet", {"selection": direct_edges, "radius_mm": RIM_FILLET})],
    "blind-pocket-direct-fillet",
)
require(rc == 0, f"direct opening fillet failed: {error}")
direct_fillet_report = native_report(direct_fillet_results)
require(direct_fillet_report.get("kernel") == "trivariate" and direct_fillet_report.get("body_status") == "native", f"direct fillet left the native kernel: {direct_fillet_report}")
direct_final = NW / "blind-pocket-direct-fillet.sc"

# Reopen the saved native document in a fresh CLI process, audit the sidecar
# definition and extract the STEP embedded by the kernel's split-edge exporter.
reopened = volume_in(str(replaced_doc), "blind-pocket-reopen")
require(abs(reopened - EXPECTED_FINAL_VOLUME) < 1e-5, "saved document changed after reopening")
audit = audit_native_document(replaced_doc, "blind-pocket-final")
direct_audit = audit_native_document(direct_final, "blind-pocket-direct-final")
require_pocket_then_cap_audit(audit, "replayed final")
require_pocket_then_cap_audit(direct_audit, "direct final")
replayed_body_digest = audit["bodies"][0]["body_digest"]
direct_body_digest = direct_audit["bodies"][0]["body_digest"]
require(replayed_body_digest == direct_body_digest, "depth replacement plus fillet replay differs from the direct native body")

step_path = NW / "blind-pocket-native.step"
step = embedded_native_step(replaced_doc, step_path)
direct_step = embedded_native_step(direct_final, NW / "blind-pocket-direct-native.step")
step_data = step.partition("\nDATA;\n")[2]
direct_step_data = direct_step.partition("\nDATA;\n")[2]
step_data_identical = bool(step_data and step_data == direct_step_data)
require("MANIFOLD_SOLID_BREP(" in step and "CLOSED_SHELL(" in step, "kernel split-edge STEP is not a closed solid")
occt = audit_occt(step_path)
require(abs(occt["volume_mm3"] - EXPECTED_FINAL_VOLUME) < 1e-5, f"OCCT volume differs from oracle: {occt}")

# An unattached finite-depth sketch cannot provide a persistent entry face.
# It must refuse before publishing or changing the native stock.
stock_digest = sha256(stock_doc)
stock_volume = volume_in(str(stock_doc), "blind-pocket-refusal-before")
body_name = stock_body["name"]
unattached_sketch = [
    {"command": "sketch.create", "params": {"plane": "XY", "name": "Unattached pocket profile"}},
    {"command": "sketch.circle.center", "params": {"center": CENTRE, "radius": RADIUS}},
    {"command": "sketch.finish", "params": {}},
    {"command": "timeline.export_script", "params": {}},
]
rc, _, probe, error = run(str(stock_doc), None, unattached_sketch, "blind-pocket-unattached-probe")
require(rc == 0, f"could not create unattached near-miss sketch: {error}")
unattached_ids = [
    command["params"]["feature"]["id"]
    for command in probe[-1]["script"]["commands"]
    if command["command"] == "timeline.add" and command["params"].get("feature", {}).get("type") == "sketch"
]
require(bool(unattached_ids), "unattached sketch feature id missing")
unattached = unattached_sketch[:3] + [
    plugin(
        "extrude",
        {
            "source_feature_id": unattached_ids[-1],
            "operation": "cut",
            "height_mm": INITIAL_DEPTH,
            "target_body": {"type": "body", "name": body_name},
        },
    ),
]
rc, _, refused, error = run(str(stock_doc), None, unattached, "blind-pocket-missing-face")
require(rc != 0, "finite-depth cut without a persistent face anchor was accepted")
require("persistent entry-face anchor" in str(error), f"refusal reason was not explicit: {error}")
require(sha256(stock_doc) == stock_digest, "refused operation changed the saved input document")
require(abs(volume_in(str(stock_doc), "blind-pocket-refusal-after") - stock_volume) < 1e-9, "refused operation changed the stock")

summary = {
    "source_sha": subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
    ).strip(),
    "kernel_cli_sha256": sha256(KERNEL),
    "wasm_sha256": sha256(NW / "stage/solidcraft-trivariate/solidcraft-trivariate.wasm"),
    "package_sha256": sha256(next((NW / "dist").glob("solidcraft-trivariate-*.zip"))),
    "stock_volume_mm3": EXPECTED_STOCK_VOLUME,
    "initial_pocket_volume_mm3": EXPECTED_INITIAL_VOLUME,
    "replaced_pocket_volume_mm3": EXPECTED_POCKET_VOLUME,
    "opening_fillet_removed_volume_mm3": opening_fillet_removed,
    "final_pocket_fillet_volume_oracle_mm3": EXPECTED_FINAL_VOLUME,
    "planner_operation": report,
    "opening_fillet": fillet_report,
    "depth_replacement": replacement_report,
    "create_undo_redo_volumes_mm3": volumes,
    "replacement_undo_redo_volumes_mm3": replacement_volumes,
    "reopened_volume_mm3": reopened,
    "document_sha256": sha256(replaced_doc),
    "stock_sidecar_audit": stock_audit,
    "sidecar_audit": audit,
    "direct_sidecar_audit": direct_audit,
    "step_sha256": sha256(step_path),
    "replayed_body_digest": replayed_body_digest,
    "direct_body_digest": direct_body_digest,
    "native_step_data_identical_to_direct": step_data_identical,
    "occt": occt,
    "missing_entry_face_refused_atomically": True,
}
(NW / "blind-pocket-acceptance.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2), flush=True)
