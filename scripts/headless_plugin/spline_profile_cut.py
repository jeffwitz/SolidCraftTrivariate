"""Exercise the Extrusion command with a periodic authored spline, in an isolated profile.

Build a package with build.sh WORKDIR, then create WORKDIR/empty.sc and run
python3 scripts/headless_plugin/spline_profile_cut.py WORKDIR.
"""
import json
from pathlib import Path
import sys

import runop


def command(command_name, **params):
    return {"command": command_name, "params": params}


def stage(doc, out, steps, label, install=True):
    code, seconds, rows, error = runop.run(str(doc), str(out) if out else None, steps, label, install=install)
    if code:
        raise RuntimeError(f"{label} exited {code}: {error}")
    if label in ("stock", "pocket", "replace", "through", "convert"):
        [report] = [r["result"] for r in rows if isinstance(r.get("result"), dict) and "planner" in r["result"]]
        assert report["kernel"] == "trivariate" and report["planner"] == "rings"
        assert report["body_status"] == "native" and report["operand_schema"] == "native_feature_ref_v1"
        if label != "stock":
            assert report["construction"] == "section_rings"
            assert report["operation"] == ("through_cut" if label in ("through", "convert") else "blind_pocket")
            assert report["treatment"] == ("replaced" if label in ("replace", "convert") else "added")
    print(f"{label}: {seconds:.2f} s", flush=True)
    return rows


def measured(rows):
    [body] = rows[-1]["bodies"]
    assert body["closed"]
    return body


def edit(depth, selected=None):
    params = {"operation": "cut", "height_mm": depth, "source_feature_id": profile_id}
    if selected:
        params["target_body"] = {"type": "body", "name": selected}
    return runop.plugin("extrude", params)


work = Path(sys.argv[1]).resolve()
runop.NW = str(work)
empty, stock, profile, blind, deeper, through = [
    work / (name + ".sc") for name in ("empty", "plate", "profile", "pocket", "deeper", "through")
]
probe = stage(empty, None, [command("plugin.inspect", path=str(work/"stage"/"solidcraft-trivariate"))], "inspect", False)
runop.APPROVAL = probe[0]["approval"]
measure = command("inspect.measure")
height = 8.0
base = measured(stage(empty, stock, [
    command("sketch.create", plane="XY", name="Plate"),
    command("sketch.rectangle.two_point", p0=[0, 0], p1=[20, 20]),
    command("sketch.finish"),
    runop.plugin("extrude", {"source_feature_id": 1, "operation": "new", "height_mm": height}),
    measure,
], "stock"))
assert abs(base["volume_mm3"] - 3200) < 1e-7
rows = stage(stock, profile, [
    command("sketch.create", plane={"face": [10, 10, height]}, name="Pocket profile"),
    command("sketch.spline.fit_point", points=[[6, 10], [10, 7], [14, 10], [10, 13]], periodic=True),
    command("sketch.finish"), command("timeline.export_script"),
], "sketch")
profile_id = [s["params"]["feature"]["id"] for s in rows[-1]["script"]["commands"]
              if s.get("params",{}).get("feature",{}).get("type") == "sketch"][-1]
pocket = measured(stage(profile, blind, [edit(2), measure], "pocket"))
replacement = measured(stage(blind, deeper, [edit(3, pocket["name"]), measure], "replace"))
hole = measured(stage(profile, through, [edit(height), measure], "through"))
converted = measured(stage(deeper, work / "converted.sc", [edit(height, replacement["name"]), measure], "convert"))
assert abs(converted["volume_mm3"] - hole["volume_mm3"]) < 1e-7
# Independent prismatic material balance from the physically measured through aperture.
area = (base["volume_mm3"]-hole["volume_mm3"])/height
assert 0 < area < 400
for case, depth in [(pocket,2),(replacement,3)]:
    error=abs(base["volume_mm3"]-case["volume_mm3"]-area*depth)
    assert error < 1e-5, error
print(json.dumps({"area_mm2":area,"volumes_mm3":[c["volume_mm3"] for c in [base,pocket,replacement,hole]]}))
