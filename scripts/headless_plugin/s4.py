"""S4.2 acceptance path in SolidCraft (headless): a local through hole after
a native fillet, then a chamfer of the new hole, save/reopen, and the
replacement of the first fillet with the cut and chamfer replayed.

Usage: python3 s4.py WORKSPACE
WORKSPACE holds stage/ and dist/ (scripts/headless_plugin/build.sh
WORKSPACE). Steps (each one reloads the document saved by the previous one,
shipped plugin limits):
  1 plate sketch (outline, periodic spline hole, square hole), native extrusion
  2 fillet 1 mm of the spline hole's top edge
  3 circle sketch attached to the top face, in a parent the fillet left
    untouched; native through cut (plus undo/redo in the same session)
  4 chamfer 0.25 mm of the new hole's top edge
  5 fillet of the spline hole replaced by 0.75 mm (cut and chamfer replayed)
  6 refusals: a circle crossing a parent boundary, a circle in a parent moved
    by the fillet (volume unchanged)
Oracles: the cut removes pi r^2 h; the chamfer removes 2 pi (r + a/3) a^2/2;
the replacement changes the volume by the same amount as the same
replacement on the plate without the hole (step 2b, independent run).
"""
import json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import runop
runop.NW = sys.argv[1]
from runop import run, plugin
NW = runop.NW
rc0, _, res0, err0 = run(NW + "/empty.sc", None, [{"command": "plugin.inspect", "params": {"path": NW + "/stage/solidcraft-trivariate"}}], "inspect", install=False)
runop.APPROVAL = res0[0]["approval"]
log = []


def note(*a):
    log.append(a)
    print(*a, flush=True)


H, R, A = 8.0, 1.5, 0.25
CUT = [46.5, 10.0]
SPLINE = [[20, 10], [18.5, 13.5], [15, 15], [11.5, 13.5], [10, 10], [11.5, 6.5], [15, 5], [18.5, 6.5]]
d = lambda k: f"{NW}/s4-{k}.sc"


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


# Cap edges of a contour: both ends and the middle on (or next to) the
# contour; the parent interfaces shown as edges on planar caps run from a
# hole to the outline and are left out.
on_spline = lambda p: math.hypot(p[0] - 15, p[1] - 10) < 6.5
near_cut = lambda p: abs(math.hypot(p[0] - CUT[0], p[1] - CUT[1]) - R) < A + 0.2


def treat(doc_in, doc_out, entry, keep, size, name):
    sel = top_edges(doc_in, keep)
    key = "radius_mm" if entry == "fillet" else "distance_mm"
    rc, dt, res, err = run(doc_in, doc_out, [plugin(entry, {"selection": sel, key: size})], name)
    return rc, round(dt, 1), (res[-1].get("result") if rc == 0 else err), len(sel)


def circle_cut(doc_in, doc_out, centre, radius, name, extra=()):
    steps = [
        {"command": "sketch.create", "params": {"plane": {"face": [centre[0], centre[1], H]}, "name": name}},
        {"command": "sketch.circle.center", "params": {"center": centre, "radius": radius}},
        {"command": "sketch.finish", "params": {}},
        {"command": "timeline.export_script", "params": {}},
    ]
    rc, dt, res, err = run(doc_in, None, steps, name + "-probe")
    if rc:
        return rc, round(dt, 1), err, None
    sketch_id = max(c["params"]["feature"]["id"] for c in res[-1]["script"]["commands"] if c["params"].get("feature", {}).get("type") == "sketch")
    steps = steps[:3] + [plugin("extrude", {"source_feature_id": sketch_id, "operation": "cut", "height_mm": H})] + list(extra)
    rc, dt, res, err = run(doc_in, doc_out, steps, name)
    cut = [x.get("result") for x in res if isinstance(x, dict) and "result" in x] if rc == 0 else []
    return rc, round(dt, 1), (cut[-1] if cut else err), (res if rc == 0 else None)


plate = [
    {"command": "sketch.create", "params": {"plane": "XY", "name": "Plate"}},
    {"command": "sketch.rectangle.two_point", "params": {"p0": [0, 0], "p1": [50, 20]}},
    {"command": "sketch.spline.control_point", "params": {"points": SPLINE, "periodic": True}},
    {"command": "sketch.line", "params": {"points": [[35, 6], [43, 6], [43, 14], [35, 14]], "closed": True}},
    {"command": "sketch.finish", "params": {}},
    plugin("extrude", {"height_mm": H, "source_feature_id": 1, "operation": "new"}),
]
rc, dt, res, err = run(NW + "/empty.sc", d(1), plate, "s4-1")
note("1 extrude", rc, round(dt, 1), err if rc else (res[-1].get("result"), measure(d(1))))
r = treat(d(1), d(2), "fillet", on_spline, 1.0, "s4-2")
note("2 fillet 1 spline", r, measure(d(2)) if r[0] == 0 else None)
r = treat(d(1), d("2b"), "fillet", on_spline, 0.75, "s4-2b")
note("2b fillet 0.75 spline (oracle run)", r[:2], measure(d("2b")) if r[0] == 0 else None)
undo = [{"command": "inspect.measure", "params": {}}, {"command": "edit.undo", "params": {}}, {"command": "inspect.measure", "params": {}},
        {"command": "edit.redo", "params": {}}, {"command": "inspect.measure", "params": {}}]
r = circle_cut(d(2), d(3), CUT, R, "s4-3", undo)
vols = [x["bodies"][0]["volume_mm3"] for x in (r[3] or []) if isinstance(x, dict) and "bodies" in x]
note("3 through cut", r[:3], "undo/redo volumes", vols)
if r[0] == 0:
    v2, v3 = volume(d(2)), volume(d(3))
    note("3 oracle pi r^2 h", round(v2 - v3, 6), round(math.pi * R * R * H, 6))
    r = treat(d(3), d(4), "chamfer", near_cut, A, "s4-4")
    note("4 chamfer new hole", r, measure(d(4)) if r[0] == 0 else None)
    if r[0] == 0:
        note("4 oracle Pappus", round(v3 - volume(d(4)), 6), round(math.pi * (R + A / 3) * A * A, 6))
        r = treat(d(4), d(5), "fillet", on_spline, 0.75, "s4-5")
        note("5 replace first fillet 1 -> 0.75", r, measure(d(5)) if r[0] == 0 else None)
        if r[0] == 0:
            note("5 oracle", round(volume(d(4)) - volume(d(5)), 6), round(volume(d(2)) - volume(d("2b")), 6))
        last = d(5) if r[0] == 0 else d(4)
        before = volume(last)
        r = circle_cut(last, None, [39.0, 17.0], 3.5, "s4-6a")
        note("6a circle crossing the parent boundary (refused)", r[:3], volume(last) == before)
        r = circle_cut(last, None, [15.0, 17.5], 1.0, "s4-6b")
        note("6b circle in a parent moved by the fillet (refused)", r[:3], volume(last) == before)
json.dump(log, open(f"{NW}/s4-log.json", "w"), default=str)
