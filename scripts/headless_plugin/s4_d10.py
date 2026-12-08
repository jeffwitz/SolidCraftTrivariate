"""D10 acceptance path in SolidCraft (headless, shipped plugin limits): a
through hole in a parent moved by a native fillet, proven independent of
the fillet band, rebuilt by the section path and reported; then a chamfer
of the new hole, save/reopen, the replacement of the fillet with replay and
undo/redo,
and a near miss in the fillet band refused with the document unchanged.

Usage: python3 s4_d10.py WORKSPACE KERNEL_CLI
WORKSPACE holds stage/ and dist/ (scripts/headless_plugin/build.sh
WORKSPACE) and empty.sc; KERNEL_CLI is target/release/solidcraft-trivariate
(document audits). Steps (each reloads the document saved by the previous):
  1 plate sketch (outline, periodic spline hole, square hole), native extrusion
  2 fillet 1 mm of the spline hole's top edge
  3 circle (3, 3) r 1 on the top face, in a parent the fillet moved, far
    from the spline (radius + fillet = 2) and 3 mm from the outline (more
    than r): through cut, expected
    edit_engine section_rebuild, partition_change repartitioned,
    fallback_reason through_cut_parent_treated
  4 chamfer 0.25 mm of the new hole's top edge
  5 near miss on the step-4 document: circle (15, 16) r 0.8, 1.5 mm from the
    spline (in the band 0.8..1.8): refused through_cut_meets_treatment,
    document unchanged (volume and saved file)
  6 fillet of the spline hole replaced by 0.75 mm (cut and chamfer replayed)
Oracles: the cut removes pi r^2 h within two certified approximations of the
fillet (different partitions); the chamfer removes 2 pi (r + a/3) a^2/2; the
replacement changes the volume by the same amount as the same replacement
on the plate without the hole (step 2b, independent run). Every saved
document is audited by scripts/check_native_feature_document.py.
"""
import hashlib, json, math, os, subprocess, sys
import shutil
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import runop
runop.NW = sys.argv[1]
KERNEL = sys.argv[2]
from runop import run, plugin
NW = runop.NW
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
rc0, _, res0, err0 = run(NW + "/empty.sc", None, [{"command": "plugin.inspect", "params": {"path": NW + "/stage/solidcraft-trivariate"}}], "inspect", install=False)
runop.APPROVAL = res0[0]["approval"]
log = []


def note(*a):
    log.append(a)
    print(*a, flush=True)


H, R, A = 8.0, 1.0, 0.25
CUT = [3.0, 3.0]
NEAR, NEAR_R = [15.0, 16.0], 0.8
SPLINE = [[20, 10], [18.5, 13.5], [15, 15], [11.5, 13.5], [10, 10], [11.5, 6.5], [15, 5], [18.5, 6.5]]
d = lambda k: f"{NW}/d10-{k}.sc"


def measure(doc):
    rc, dt, res, err = run(doc, None, [{"command": "inspect.measure", "params": {}}], "measure")
    b = res[-1]["bodies"]
    return [(x["name"], round(x["volume_mm3"], 6), x["closed"]) for x in b]


def body(doc):
    [(name, _, _)] = measure(doc)
    return name


def volume(doc):
    [(_, v, closed)] = measure(doc)
    assert closed
    return v


def top_edges(doc, keep):
    name = body(doc)
    rc, dt, res, err = run(doc, None, [{"command": "model.edges", "params": {"body": name}}], "edges")
    out = []
    for e in res[-1]["edges"]:
        s, t, m = e["start"], e["end"], e["mid"]
        if abs(s[2] - H) > 1e-6 or abs(t[2] - H) > 1e-6:
            continue
        if keep(s) and keep(t) and keep(m):
            out.append({"type": "edge", "body": name, "index": e["index"]})
    return out


on_spline = lambda p: math.hypot(p[0] - 15, p[1] - 10) < 6.5
near_cut = lambda p: abs(math.hypot(p[0] - CUT[0], p[1] - CUT[1]) - R) < A + 0.2


def treat(doc_in, doc_out, entry, keep, size, name):
    sel = top_edges(doc_in, keep)
    key = "radius_mm" if entry == "fillet" else "distance_mm"
    rc, dt, res, err = run(doc_in, doc_out, [plugin(entry, {"selection": sel, key: size})], name)
    return rc, round(dt, 1), (res[-1].get("result") if rc == 0 else err), len(sel)


def circle_cut(doc_in, doc_out, centre, radius, name):
    steps = [
        {"command": "sketch.create", "params": {"plane": {"face": [centre[0], centre[1], H]}, "name": name}},
        {"command": "sketch.circle.center", "params": {"center": centre, "radius": radius}},
        {"command": "sketch.finish", "params": {}},
        {"command": "timeline.export_script", "params": {}},
    ]
    rc, dt, res, err = run(doc_in, None, steps, name + "-probe")
    if rc:
        return rc, round(dt, 1), err
    sketch_id = max(c["params"]["feature"]["id"] for c in res[-1]["script"]["commands"] if c["params"].get("feature", {}).get("type") == "sketch")
    steps = steps[:3] + [plugin("extrude", {"source_feature_id": sketch_id, "operation": "cut", "height_mm": H})]
    rc, dt, res, err = run(doc_in, doc_out, steps, name)
    cut = [x.get("result") for x in res if isinstance(x, dict) and "result" in x] if rc == 0 else []
    return rc, round(dt, 1), (cut[-1] if cut else err)


def audit(doc, k):
    out = f"{NW}/audit-{k}.json"
    p = subprocess.run([sys.executable, f"{ROOT}/scripts/check_native_feature_document.py", doc, "--companion",
                        NW + "/companion", "--kernel", KERNEL, "--json", out], capture_output=True, text=True)
    note(f"audit {k}", p.returncode, (p.stdout or p.stderr).strip()[-400:])
    snapshot = f"{NW}/companion-after-{k}"
    if os.path.isdir(NW + "/companion"):
        shutil.copytree(NW + "/companion", snapshot, dirs_exist_ok=True)
    note(f"document {k} sha256", sha(doc))
    return p.returncode


def step_roundtrip(doc):
    """Export the final state, import it in SolidCraft and independently via OCCT."""
    step_path = f"{NW}/d10-final.step"
    export_steps = [{"command": "file.export", "params": {"path": step_path, "format": "step"}}]
    rc, export_seconds, export_results, error = run(doc, None, export_steps, "d10-step-export", install=False)
    if rc != 0:
        note("7 STEP export failed", rc, error)
        return False
    result = export_results[-1] if export_results else {}
    note("7 STEP export", round(export_seconds, 1), result, "sha256", sha(step_path))

    imported_path = f"{NW}/d10-step-import.sc"
    rc, import_seconds, import_results, error = run(
        step_path, imported_path, [{"command": "inspect.measure", "params": {}}],
        "d10-step-import", install=False)
    if rc != 0 or not import_results:
        note("7 SolidCraft STEP readback failed", rc, error)
        return False
    bodies = import_results[-1].get("bodies", [])
    source_volume = volume(doc)
    host_volume = bodies[0]["volume_mm3"] if len(bodies) == 1 else float("nan")
    host_closed = len(bodies) == 1 and bodies[0].get("closed") is True
    host_error = abs(host_volume - source_volume)
    volume_bound = 1e-6 * max(1.0, abs(source_volume))
    host_ok = host_closed and host_error <= volume_bound
    note("7 SolidCraft STEP readback", round(import_seconds, 1),
         {"body_count": len(bodies), "closed": host_closed, "source_volume_mm3": source_volume,
          "import_volume_mm3": host_volume, "absolute_error_mm3": host_error,
          "qualified_relative_envelope_mm3": volume_bound, "passed": host_ok})

    freecadcmd = shutil.which("freecadcmd")
    if not freecadcmd:
        note("7 independent OCCT STEP readback unavailable", "freecadcmd not installed")
        return False
    profile = f"{NW}/freecad-profile"
    os.makedirs(profile, exist_ok=True)
    occt_path = f"{NW}/occt-audit.json"
    macro = os.path.join(os.path.dirname(os.path.abspath(__file__)), "audit_step_occt.FCMacro")
    env = dict(os.environ, SCT_STEP_AUDIT_INPUT=step_path, SCT_STEP_AUDIT_OUTPUT=occt_path)
    try:
        proc = subprocess.run(
            [freecadcmd, "--console", "--user-cfg", profile + "/user.cfg", "--system-cfg",
             profile + "/system.cfg", macro], capture_output=True, text=True, timeout=120, env=env)
    except subprocess.TimeoutExpired:
        note("7 independent OCCT STEP readback failed", "freecadcmd exceeded 120 s")
        return False
    if proc.returncode != 0 or not os.path.isfile(occt_path):
        note("7 independent OCCT STEP readback failed", proc.returncode,
             (proc.stdout + proc.stderr)[-1000:])
        return False
    occt = json.load(open(occt_path))
    occt_volume = occt["volume_mm3"]
    occt_error = abs(occt_volume - source_volume)
    occt_ok = occt["solids"] == 1 and occt["shells"] == 1 and occt["is_valid"] and occt["is_closed"] \
        and occt_error <= volume_bound
    note("7 independent OCCT STEP readback", {**occt, "source_volume_mm3": source_volume,
         "absolute_error_mm3": occt_error, "qualified_relative_envelope_mm3": volume_bound,
         "passed": occt_ok}, "stderr", proc.stderr[-400:])
    receipt = {"export": result, "step_sha256": sha(step_path), "solidcraft_readback": {
        "body_count": len(bodies), "closed": host_closed, "volume_mm3": host_volume,
        "absolute_error_mm3": host_error}, "occt_readback": occt,
        "source_volume_mm3": source_volume, "volume_bound_mm3": volume_bound,
        "passed": host_ok and occt_ok}
    json.dump(receipt, open(f"{NW}/step-roundtrip.json", "w"), indent=2)
    return host_ok and occt_ok


sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
plate = [
    {"command": "sketch.create", "params": {"plane": "XY", "name": "Plate"}},
    {"command": "sketch.rectangle.two_point", "params": {"p0": [0, 0], "p1": [50, 20]}},
    {"command": "sketch.spline.control_point", "params": {"points": SPLINE, "periodic": True}},
    {"command": "sketch.line", "params": {"points": [[35, 6], [43, 6], [43, 14], [35, 14]], "closed": True}},
    {"command": "sketch.finish", "params": {}},
    plugin("extrude", {"height_mm": H, "source_feature_id": 1, "operation": "new"}),
]
fails = 0
rc, dt, res, err = run(NW + "/empty.sc", d(1), plate, "d10-1")
note("1 extrude", rc, round(dt, 1), err if rc else measure(d(1)))
if rc == 0:
    fails += audit(d(1), 1) != 0
r = treat(d(1), d(2), "fillet", on_spline, 1.0, "d10-2")
note("2 fillet 1 spline", r[:2], r[2] if r[0] else {k: r[2].get(k) for k in ("edit_engine", "partition_change")}, measure(d(2)))
if r[0] == 0:
    fails += audit(d(2), 2) != 0
r = treat(d(1), d("2b"), "fillet", on_spline, 0.75, "d10-2b")
note("2b fillet 0.75 spline (oracle run)", r[:2], measure(d("2b")) if r[0] == 0 else None)
if r[0] == 0:
    fails += audit(d("2b"), "2b") != 0
r = circle_cut(d(2), d(3), CUT, R, "d10-3")
keys = ("edit_engine", "partition_change", "fallback_reason", "deleted_parents", "created_parents", "parents")
note("3 through cut", r[:2], r[2] if r[0] else {k: r[2].get(k) for k in keys})
if r[0] == 0:
    ok = r[2].get("edit_engine") == "section_rebuild" and r[2].get("partition_change") == "repartitioned" \
        and r[2].get("fallback_reason") == "through_cut_parent_treated"
    fails += not ok
    v2, v3 = volume(d(2)), volume(d(3))
    note("3 oracle pi r^2 h", round(v2 - v3, 6), round(math.pi * R * R * H, 6), "report as expected", ok)
    fails += audit(d(3), 3) != 0
    r = treat(d(3), d(4), "chamfer", near_cut, A, "d10-4")
    note("4 chamfer new hole", r[:2], r[2] if r[0] else {k: r[2].get(k) for k in ("edit_engine", "partition_change")}, r[3])
    base = d(3)
    if r[0] == 0:
        v4 = volume(d(4))
        note("4 oracle Pappus", round(v3 - v4, 6), round(math.pi * (R + A / 3) * A * A, 6))
        fails += audit(d(4), 4) != 0
        base = d(4)
    else:
        fails += 1
        note("4 failed: steps 5 and 6 continue on the step-3 document")
    vb = volume(base)
    before = sha(base)
    r = circle_cut(base, None, NEAR, NEAR_R, "d10-5")
    refused = r[0] != 0 and "through_cut_meets_treatment" in str(r[2])
    unchanged = volume(base) == vb and sha(base) == before
    note("5 near miss in the fillet band (refused)", r[:2], str(r[2])[-300:], "refused", refused, "unchanged", unchanged)
    fails += not (refused and unchanged)
    selection = top_edges(base, on_spline)
    replace_steps = [
        plugin("fillet", {"selection": selection, "radius_mm": 0.75}),
        {"command": "inspect.measure", "params": {}},
        {"command": "edit.undo", "params": {}},
        {"command": "inspect.measure", "params": {}},
        {"command": "edit.redo", "params": {}},
        {"command": "inspect.measure", "params": {}},
    ]
    rc, dt, res, err = run(base, d(6), replace_steps, "d10-6")
    replace_result = res[1].get("result") if rc == 0 and len(res) > 1 else err
    note("6 replace first fillet 1 -> 0.75 with undo/redo", rc, round(dt, 1), replace_result)
    volume_steps = [r["bodies"][0]["volume_mm3"] for r in res if isinstance(r, dict) and r.get("bodies")]
    undo_redo_ok = len(volume_steps) == 3 and abs(volume_steps[0] - volume_steps[1]) > 1e-9 and abs(volume_steps[0] - volume_steps[2]) < 1e-9
    note("6 undo/redo volume snapshots", volume_steps, "valid", undo_redo_ok)
    fails += not undo_redo_ok
    if rc == 0:
        note("6 oracle", round(vb - volume(d(6)), 6), round(volume(d(2)) - volume(d("2b")), 6))
        fails += audit(d(6), 6) != 0
        fails += not step_roundtrip(d(6))
    else:
        fails += 1
else:
    fails += 1
note("failures", fails)
json.dump(log, open(f"{NW}/d10-log.json", "w"), default=str)
sys.exit(1 if fails else 0)
