"""Headless SolidCraft driver for the trivariate plugin (acceptance runs).

Each run loads a document, installs the packaged plugin in an isolated
profile (XDG_DATA_HOME and SOLIDCRAFT_SETTINGS_DIR under the workspace; the
headless CLI keeps grants only for one session, so every script installs
first), runs steps and saves to a new document. Never point it at the
owner's documents: copy them into the workspace first.
"""
import json, os, signal, subprocess, sys, time
NW = sys.argv[1]  # workspace: dist/, stage/, xdg/, settings/, companion/
APPROVAL = None  # set by acceptance.py from plugin.inspect of stage/
PLUGIN = NW + "/xdg/solidcraft/plugins/solidcraft-trivariate"

def plugin(entry, params):
    return {"command": "plugin.run", "params": {"path": PLUGIN, "approval": APPROVAL, "entry": entry, "params": params}}

def install_steps():
    import glob
    z = glob.glob(NW + "/dist/*.zip")[0]
    with open(NW + "/dry.out.json") as dry_output:
        d = json.load(dry_output)
    r = d[0] if isinstance(d, list) else d["results"][0]
    return [{"command": "plugin.install", "params": {"path": z, "replace": True, "approval": r["approval"], "archive": r["archive"],
             "approve": {"command_groups": ["file"], "folders": [{"name": "companion", "path": NW + "/companion", "read": True, "write": True}]}}}]

def run(doc_in, doc_out, steps, name, install=True):
    if install:
        steps = install_steps() + steps
    script = NW + "/" + name + ".json"
    with open(script, "w") as script_output:
        json.dump(steps, script_output)
    cmd = ["solidcraft-cli", "run", script, "--in", doc_in, "--results", "--quiet", "--json-out", NW + "/" + name + ".out.json"]
    if doc_out:
        cmd += ["--save", doc_out]
    profile_path = None
    if os.environ.get("RUNOP_PROFILE_COMMAND") == name:
        profile_path = NW + "/" + name + "-profile.json"
        cmd += ["--timings", "--profile", "--profile-out", profile_path]
    # Diagnostic runs only (never qualification): RUNOP_LIMITS names a
    # --plugin-limits file raising the host ceilings.
    if os.environ.get("RUNOP_LIMITS"):
        cmd += ["--plugin-limits", os.environ["RUNOP_LIMITS"]]
    t = time.monotonic()
    timeout_seconds = float(os.environ.get("SOLIDCRAFT_RUNOP_TIMEOUT_SECONDS", "900"))
    env = dict(os.environ, XDG_DATA_HOME=NW + "/xdg", SOLIDCRAFT_SETTINGS_DIR=NW + "/settings")
    p = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
        start_new_session=True,
    )
    timed_out = False
    try:
        stdout, stderr = p.communicate(timeout=timeout_seconds)
    except subprocess.TimeoutExpired:
        timed_out = True
        try:
            os.killpg(p.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
        try:
            stdout, stderr = p.communicate(timeout=5)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(p.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            stdout, stderr = p.communicate()
    dt = time.monotonic() - t
    try:
        with open(NW + "/" + name + ".out.json") as command_output:
            out = json.load(command_output)
    except Exception:
        out = None
    if profile_path:
        with open(NW + "/" + name + "-profile.stdout.log", "w") as profile_stdout:
            profile_stdout.write(stdout or "")
        with open(NW + "/" + name + "-profile.stderr.log", "w") as profile_stderr:
            profile_stderr.write(stderr or "")
    results = out if isinstance(out, list) else (out or {}).get("results", [])
    error = None if isinstance(out, list) else (out or {}).get("error")
    if timed_out:
        error = f"solidcraft-cli command exceeded external wall limit ({timeout_seconds:g}s); process group terminated"
    return 124 if timed_out else p.returncode, dt, results, error or (stderr or "")[-600:]

BODY = "SolidCraft boundary"
OUT = [-18.5, 48.5, -17.5, 19.5]  # outline x min/max, y min/max

def edges(doc):
    rc, dt, res, err = run(doc, None, [{"command": "model.edges", "params": {"body": BODY}}], "edges")
    return res[-1]["edges"]

def top(doc, which, z=12.0):
    """Top cap edges on the outline (within 1.6 mm of the box) or on the spline."""
    out = []
    for e in edges(doc):
        s, t = e["start"], e["end"]
        if abs(s[2] - z) > 1e-6 or abs(t[2] - z) > 1e-6:
            continue
        near = lambda p: min(abs(p[0] - OUT[0]), abs(p[0] - OUT[1]), abs(p[1] - OUT[2]), abs(p[1] - OUT[3])) < 1.6
        ends = [near(s), near(t), near(e["mid"])]
        if (which == "outline" and all(ends)) or (which == "spline" and not any(ends)):
            out.append({"type": "edge", "body": BODY, "index": e["index"]})
    return out

def measure(doc):
    rc, dt, res, err = run(doc, None, [{"command": "inspect.measure", "params": {}}], "measure")
    b = res[-1]["bodies"][0]
    return b["volume_mm3"], b["closed"], b["faces"]

def op(doc_in, doc_out, entry, which, size, name, extra=()):
    sel = top(doc_in, which)
    key = "radius_mm" if entry == "fillet" else "distance_mm"
    rc, dt, res, err = run(doc_in, doc_out, [plugin(entry, {"selection": sel, key: size})] + list(extra), name)
    return rc, round(dt, 1), (res[1].get("result") if rc == 0 and len(res) > 1 else err), len(sel)
