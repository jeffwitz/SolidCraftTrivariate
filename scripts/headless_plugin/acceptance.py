"""Acceptance path of the embedded cap edits in SolidCraft (headless).

Usage: python3 acceptance.py WORKSPACE PREFIX fillet-first|chamfer-first
WORKSPACE holds doc0.sc (a copy of a document with a spline-hole sketch,
feature 1 = sketch, feature 2 = an earlier import to replace), stage/ (the
staged plugin folder) and dist/ (the packaged .zip). Steps: extrude, two cap
treatments, replacement, undo/redo, reopen + new edit, a large outline
chamfer, a request beyond the admissible range (refused); each step reloads
the document saved by the previous one. Build the package first with
scripts/headless_plugin/build.sh WORKSPACE.
"""
import sys, json
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import runop
runop.NW = sys.argv[1]
from runop import *
NW = runop.NW
rc0, _, res0, err0 = run(NW + "/doc0.sc", None, [{"command": "plugin.inspect", "params": {"path": NW + "/stage/solidcraft-trivariate"}}], "inspect", install=False)
runop.APPROVAL = res0[0]["approval"]
log = []
def note(*a):
    log.append(a); print(*a, flush=True)

def bottom(doc):
    out = []
    for e in edges(doc):
        s, t = e["start"], e["end"]
        if abs(s[2]) > 1e-6 or abs(t[2]) > 1e-6: continue
        near = lambda p: min(abs(p[0]-OUT[0]), abs(p[0]-OUT[1]), abs(p[1]-OUT[2]), abs(p[1]-OUT[3])) < 1.6
        if not any([near(s), near(t), near(e["mid"])]): out.append({"type":"edge","body":BODY,"index":e["index"]})
    return out

prefix = sys.argv[2]
d = lambda k: f"{NW}/{prefix}{k}.sc"
rc, dt, res, err = run(NW+"/doc0.sc", d(1), [{"command":"timeline.delete","params":{"feature":2}},
    plugin("extrude", {"height_mm":12, "source_feature_id":1, "operation":"new"})], prefix+"1")
note("1 extrude", rc, round(dt,1), err if rc else measure(d(1)))
order = sys.argv[3]
first = ("fillet", "spline", 2.0) if order == "fillet-first" else ("chamfer", "outline", 1.5)
second = ("chamfer", "outline", 1.0) if order == "fillet-first" else ("fillet", "spline", 1.0)
r = op(d(1), d(2), *first, prefix+"2"); note("2", first, r, measure(d(2)) if r[0]==0 else None)
r = op(d(2), d(3), *second, prefix+"3"); note("3", second, r, measure(d(3)) if r[0]==0 else None)
rep = (first[0], first[1], first[2] * 0.75)
r = op(d(3), d(4), *rep, prefix+"4"); note("4 replace", rep, r, measure(d(4)) if r[0]==0 else None)
sel = top(d(3), rep[1]); key = "radius_mm" if rep[0] == "fillet" else "distance_mm"
rc, dt, res, err = run(d(3), d(5), [plugin(rep[0], {"selection": sel, key: rep[2]}), {"command":"inspect.measure","params":{}},
    {"command":"edit.undo","params":{}}, {"command":"inspect.measure","params":{}}, {"command":"edit.redo","params":{}}, {"command":"inspect.measure","params":{}}], prefix+"5")
note("5 undo/redo volumes", rc, round(dt,1), [x["bodies"][0]["volume_mm3"] for x in res if isinstance(x, dict) and "bodies" in x] if rc == 0 else err)
sel = bottom(d(5))
rc, dt, res, err = run(d(5), d(6), [plugin("chamfer", {"selection": sel, "distance_mm": 0.5})], prefix+"6")
note("6 reopen + bottom chamfer 0.5", rc, round(dt,1), res[-1].get("result") if rc == 0 else err, measure(d(6)) if rc == 0 else None)
last = d(6) if rc == 0 else d(5)
before = measure(last)
r = op(last, d(7), "chamfer", "outline", 6.0, prefix+"7")
note("7 outline chamfer 6 (replaces the outline treatment)", r[0], r[1], r[2], measure(d(7)) if r[0] == 0 else None, "before", before)
r = op(last, None, "fillet", "spline", 20.0, prefix+"8")
note("8 fillet 20 mm on a 12 mm part (must be refused)", r[0], r[1], r[2], "after", measure(last))
json.dump(log, open(f"{NW}/{prefix}log.json", "w"), default=str)
