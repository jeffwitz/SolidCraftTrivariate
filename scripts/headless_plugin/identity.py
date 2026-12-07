"""Native feature identity in SolidCraft (headless): D-S3.3 cases.

Usage: python3 identity.py WORKSPACE
WORKSPACE holds doc0.sc (a copy, never the owner's original: feature 1 =
rectangle + spline-hole sketch, feature 2 = an earlier import), stage/,
dist/ and dry.out.json (build.sh WORKSPACE). Cases: two independent
documents from one recipe and timeline; a feature duplicated in one
document; a whole document copied; a document moved and renamed; and
independent edits of two copies after save and reopen. Checks that no edit
of one document changes the definition, the reference or the revisions of
another (every revision file is hashed before and after each edit).
"""
import sys, os, json, glob, hashlib, shutil, zipfile, re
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

def refs(doc):
    """Every native reference embedded in the document's STEP blobs (uuid, revision prefix, host feature)."""
    out = []
    with zipfile.ZipFile(doc) as z:
        for n in z.namelist():
            if not n.endswith(".step"):
                continue
            parts = {}
            for m in re.finditer(r"/\* SOLIDCRAFT_TRIVARIATE_MODEL_V1_PART:(\d+)/(\d+):([0-9a-f]*) \*/", z.read(n).decode("ascii", "replace")):
                parts[int(m.group(1))] = m.group(3)
            if parts:
                model = json.loads(bytes.fromhex("".join(parts[k] for k in sorted(parts))))
                if model.get("schema") == "native_feature_ref_v1":
                    out.append((model["uuid"], model["revision"].replace("sha256:", "")[:12], model["host_feature"]))
    return sorted(set(out), key=str)

def store():
    return {p[len(NW) + 1:]: hashlib.sha256(open(p, "rb").read()).hexdigest() for p in glob.glob(NW + "/companion/native/*/*.json")}

def unchanged(before, after):
    return all(after.get(k) == v for k, v in before.items())

d = lambda k: f"{NW}/I{k}.sc"
extrude = [{"command": "timeline.delete", "params": {"feature": 2}},
           plugin("extrude", {"height_mm": 12, "source_feature_id": 1, "operation": "new"})]
# 1. Two independent documents, same recipe and timeline.
rc, dt, res, err = run(NW + "/doc0.sc", d("a"), extrude, "Ia"); note("1a extrude doc A", rc, round(dt, 1), refs(d("a")) if rc == 0 else err)
rc, dt, res, err = run(NW + "/doc0.sc", d("b"), extrude, "Ib"); note("1b extrude doc B", rc, round(dt, 1), refs(d("b")) if rc == 0 else err)
ua, ub = refs(d("a"))[0][0], refs(d("b"))[0][0]
note("1 distinct UUIDs", ua != ub, ua, ub)
# 3. Whole document copy; 4. moved and renamed copy.
shutil.copy(d("a"), d("a_copy"))
os.makedirs(NW + "/moved", exist_ok=True)
shutil.copy(d("a"), NW + "/moved/renamed.sc")
# 5. Independent edits after save and reopen.
s0 = store()
r = op(d("a"), d("a1"), "fillet", "spline", 2.0, "Ia1"); note("5a fillet 2 on A", r[0], r[1], {k: r[2].get(k) for k in ("edit_engine", "identity", "uuid", "revision")} if r[0] == 0 else r[2], refs(d("a1")) if r[0] == 0 else None)
s1 = store(); note("5a earlier revisions unchanged", unchanged(s0, s1), len(s0), "->", len(s1))
note("5a copy and B untouched", refs(d("a_copy")) == refs(d("a")), refs(d("b")))
r = op(d("a_copy"), d("c1"), "chamfer", "outline", 1.0, "Ic1"); note("5c chamfer 1 on the copy of A", r[0], r[1], {k: r[2].get(k) for k in ("edit_engine", "identity", "uuid", "revision")} if r[0] == 0 else r[2], refs(d("c1")) if r[0] == 0 else None)
s2 = store(); note("5c earlier revisions unchanged", unchanged(s1, s2), len(s2))
note("5c A after its own edit still loads", measure(d("a1")))
r = op(d("a1"), d("a2"), "chamfer", "outline", 1.0, "Ia2"); note("5a' reopen A + chamfer 1", r[0], r[1], {k: r[2].get(k) for k in ("edit_engine", "identity")} if r[0] == 0 else r[2], measure(d("a2")) if r[0] == 0 else None)
r = op(d("b"), d("b1"), "chamfer", "outline", 1.5, "Ib1"); note("5b chamfer 1.5 on B", r[0], r[1], {k: r[2].get(k) for k in ("edit_engine", "identity", "uuid")} if r[0] == 0 else r[2])
s3 = store(); note("5b earlier revisions unchanged", unchanged(s2, s3), len(s3))
r = op(NW + "/moved/renamed.sc", NW + "/moved/renamed1.sc", "fillet", "spline", 1.0, "Im1"); note("4 moved+renamed copy: fillet 1", r[0], r[1], {k: r[2].get(k) for k in ("edit_engine", "identity", "uuid")} if r[0] == 0 else r[2])
# 2. Duplicate the feature inside one document (copy/paste of the import).
rc, dt, res, err = run(d("a"), d("dup"), [{"command": "timeline.copy", "params": {"features": [2]}}, {"command": "timeline.paste", "params": {}}, {"command": "model.body_features", "params": {}}], "Idup", install=True)
note("2 paste of the import", rc, round(dt, 1), res[-1] if rc == 0 else err, refs(d("dup")) if rc == 0 else None)
if rc == 0:
    bodies = [b["body"] for b in res[-1]["bodies"]]
    note("2 bodies", bodies)
    last = bodies[-1]
    es = run(d("dup"), None, [{"command": "model.edges", "params": {"body": last}}], "edges")[2][-1]["edges"]
    sel = []
    for e in es:
        s, t = e["start"], e["end"]
        if abs(s[2] - 12) > 1e-6 or abs(t[2] - 12) > 1e-6: continue
        near = lambda p: min(abs(p[0] - OUT[0]), abs(p[0] - OUT[1]), abs(p[1] - OUT[2]), abs(p[1] - OUT[3])) < 1.6
        if all([near(s), near(t), near(e["mid"])]): sel.append({"type": "edge", "body": last, "index": e["index"]})
    s4 = store()
    rc, dt, res, err = run(d("dup"), d("dup1"), [plugin("chamfer", {"selection": sel, "distance_mm": 1.0})], "Idup1")
    rr = res[-1].get("result") if rc == 0 else err
    note("2 chamfer on the pasted copy", rc, round(dt, 1), {k: rr.get(k) for k in ("edit_engine", "identity", "uuid")} if rc == 0 else rr, refs(d("dup1")) if rc == 0 else None)
    note("2 earlier revisions unchanged", unchanged(s4, store()))
# 2'. Duplicate a bound (already edited) feature; 3'. copy an edited document.
def outline_top(doc, body):
    es = run(doc, None, [{"command": "model.edges", "params": {"body": body}}], "edges")[2][-1]["edges"]
    near = lambda p: min(abs(p[0] - OUT[0]), abs(p[0] - OUT[1]), abs(p[1] - OUT[2]), abs(p[1] - OUT[3])) < 1.6
    return [{"type": "edge", "body": body, "index": e["index"]} for e in es
            if abs(e["start"][2] - 12) < 1e-6 and abs(e["end"][2] - 12) < 1e-6 and all([near(e["start"]), near(e["end"]), near(e["mid"])])]
rc, dt, res, err = run(d("a1"), d("dupb"), [{"command": "timeline.copy", "params": {"features": [2]}}, {"command": "timeline.paste", "params": {}}], "Idupb")
s5 = store()
rc, dt, res, err = run(d("dupb"), d("dupb1"), [plugin("chamfer", {"selection": outline_top(d("dupb"), "SolidCraft boundary (2)"), "distance_mm": 1.0})], "Idupb1")
rr = res[-1].get("result") if rc == 0 else err
note("2' chamfer on a pasted bound feature", rc, round(dt, 1), {k: rr.get(k) for k in ("edit_engine", "identity", "uuid")} if rc == 0 else rr, refs(d("dupb1")) if rc == 0 else None)
note("2' earlier revisions unchanged", unchanged(s5, store()))
shutil.copy(d("a1"), d("a1_copy"))
s6 = store(); ra1 = refs(d("a1"))
r = op(d("a1_copy"), d("a1c"), "chamfer", "outline", 0.75, "Ia1c"); note("3' edited copy of an edited document", r[0], r[1], {k: r[2].get(k) for k in ("edit_engine", "identity", "uuid", "revision")} if r[0] == 0 else r[2])
note("3' original reference and revisions untouched", refs(d("a1")) == ra1, unchanged(s6, store()), "original still edits:", op(d("a1"), d("a1b"), "chamfer", "outline", 1.25, "Ia1b")[2].get("revision"))
note("final store", len(store()), "identity claims", len(glob.glob(NW + "/companion/native/*/identity.json")))
json.dump(log, open(f"{NW}/Ilog.json", "w"), default=str)
