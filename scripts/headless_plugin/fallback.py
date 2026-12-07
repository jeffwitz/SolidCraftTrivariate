"""Reported section rebuild (D-S3.2) in SolidCraft (headless).

Usage: python3 fallback.py WORKSPACE SOURCE.sc SKETCH IMPORT XMIN XMAX YMIN YMAX
SOURCE.sc is a copy (never the owner's original) of a document with a
rectangle + spline-hole sketch (feature SKETCH) and an earlier import
(feature IMPORT, deleted first); the outline box selects the edges. Steps:
extrude 12 mm, chamfer 1 mm on the outline top (native), fillet 2 mm on the
spline top (folds on the base partition: rebuilt by the section path and
reported), reopen + bottom chamfer 0.5 mm on the spline (native on the
rebuilt state), the same edit then undo/redo in one session. Build the package first (build.sh WORKSPACE).
"""
import sys, json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import runop
runop.NW = sys.argv[1]
from runop import *
NW = runop.NW
src, sketch, imp = sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
runop.OUT = [float(v) for v in sys.argv[5:9]]
rc0, _, res0, err0 = run(src, None, [{"command": "plugin.inspect", "params": {"path": NW + "/stage/solidcraft-trivariate"}}], "inspect", install=False)
runop.APPROVAL = res0[0]["approval"]
log = []
def note(*a):
    log.append(a); print(*a, flush=True)
keys = ["edit_engine", "partition_change", "fallback_reason", "treatment", "native_edits", "changed_parents", "revision"]
def short(r):
    return {k: r[2][k] for k in keys} if r[0] == 0 and isinstance(r[2], dict) else r[2]
d = lambda k: f"{NW}/F{k}.sc"
rc, dt, res, err = run(src, d(1), [{"command": "timeline.delete", "params": {"feature": imp}},
    plugin("extrude", {"height_mm": 12, "source_feature_id": sketch, "operation": "new"})], "F1")
note("1 extrude", rc, round(dt, 1), err if rc else measure(d(1)))
r = op(d(1), d(2), "chamfer", "outline", 1.0, "F2"); note("2 chamfer 1 outline", r[1], short(r), measure(d(2)) if r[0] == 0 else None)
r = op(d(2), d(3), "fillet", "spline", 2.0, "F3"); note("3 fillet 2 spline", r[1], short(r), measure(d(3)) if r[0] == 0 else None)
sel = []
for e in edges(d(3)):
    s, t = e["start"], e["end"]
    if abs(s[2]) > 1e-6 or abs(t[2]) > 1e-6: continue
    O = runop.OUT
    near = lambda p: min(abs(p[0]-O[0]), abs(p[0]-O[1]), abs(p[1]-O[2]), abs(p[1]-O[3])) < 1.6
    if not any([near(s), near(t), near(e["mid"])]): sel.append({"type": "edge", "body": BODY, "index": e["index"]})
rc, dt, res, err = run(d(3), d(4), [plugin("chamfer", {"selection": sel, "distance_mm": 0.5})], "F4")
res4 = res[-1].get("result") if rc == 0 else err
note("4 reopen + bottom chamfer 0.5 spline", round(dt, 1), {k: res4[k] for k in keys} if rc == 0 else err, measure(d(4)) if rc == 0 else None)
rc, dt, res, err = run(d(3), None, [plugin("chamfer", {"selection": sel, "distance_mm": 0.5}), {"command": "inspect.measure", "params": {}}, {"command": "edit.undo", "params": {}},
    {"command": "inspect.measure", "params": {}}, {"command": "edit.redo", "params": {}}, {"command": "inspect.measure", "params": {}}], "F5")
note("5 edit, undo, redo volumes", rc, round(dt, 1), [x["bodies"][0]["volume_mm3"] for x in res if isinstance(x, dict) and "bodies" in x] if rc == 0 else err)
json.dump(log, open(f"{NW}/Flog.json", "w"), default=str)
