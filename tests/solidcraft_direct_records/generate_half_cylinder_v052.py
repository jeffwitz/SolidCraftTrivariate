"""Generate a half-cylinder with a non-periodic rational semicircle patch."""

import json
import math
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / os.environ.get("SCT_DIRECT_RECORDS_BUILD", "build/solidcraft-direct-records-0.52.0")
R, H, TOL = 5.0, 12.0, 1e-8
W = math.sqrt(0.5)
KNOTS = [0, 0, 0, math.pi / 2, math.pi / 2, math.pi, math.pi, math.pi]
CTRL = [(R, 0, 1), (R, R, W), (0, R, 1), (-R, R, W), (-R, 0, 1)]


def rational_curve_3d(z):
    return {
        "kind": "rational_spline",
        "knots": KNOTS,
        "homogeneous": [[x * w, y * w, z * w, w] for x, y, w in CTRL],
    }


def rational_cap_curve(bottom):
    sign = -1 if bottom else 1
    return {
        "kind": "rational_spline",
        "knots": KNOTS,
        "homogeneous": [[ (x + R) * w, sign * y * w, w] for x, y, w in CTRL],
    }


def line_curve(a, b):
    return {"kind": "line", "start": a, "end": b}


def line_uv(a, b):
    return {"kind": "spline", "knots": [0, 0, 1, 1], "points": [a, b]}


def arc_uv(z):
    return {"kind": "spline", "knots": [0, 0, math.pi, math.pi], "points": [[0, z], [math.pi, z]]}


def edge(curve, nurbs, a, b, uses):
    return {"curve": curve, "nurbs": nurbs, "interval": [0, 1] if curve["kind"] == "line" else [0, math.pi],
            "vertices": [a, b], "tolerance": TOL, "uses": uses}


def use(face, pos, forward):
    return {"face": face, "loop": 0, "position": pos, "upper": not forward}


def coedge(index, forward, pcurve):
    return {"edge": index, "forward": forward, "pcurve": pcurve}


def main():
    vertices = [
        {"point": [-R, 0, 0], "tolerance": TOL},
        {"point": [R, 0, 0], "tolerance": TOL},
        {"point": [-R, 0, H], "tolerance": TOL},
        {"point": [R, 0, H], "tolerance": TOL},
    ]
    edges = [
        edge(line_curve([-R, 0, 0], [R, 0, 0]), None, 0, 1, [use(0, 0, False), use(3, 0, True)]),
        edge(rational_curve_3d(0), None, 1, 0, [use(0, 1, False), use(2, 0, True)]),
        edge(line_curve([-R, 0, H], [R, 0, H]), None, 2, 3, [use(1, 0, True), use(3, 2, False)]),
        edge(rational_curve_3d(H), None, 3, 2, [use(1, 1, True), use(2, 2, False)]),
        edge(line_curve([-R, 0, 0], [-R, 0, H]), None, 0, 2, [use(2, 1, True), use(3, 3, False)]),
        edge(line_curve([R, 0, 0], [R, 0, H]), None, 1, 3, [use(2, 3, False), use(3, 1, True)]),
    ]
    bottom = {"surface": {"kind": "plane", "origin": [-R, 0, 0], "u_axis": [1, 0, 0], "v_axis": [0, -1, 0]},
              "domain": [[0, 2 * R], [-R, R]], "loops": [{"kind": "edges", "edges": [coedge(0, False, line_uv([0, 0], [2 * R, 0])), coedge(1, False, rational_cap_curve(True))]}]}
    top = {"surface": {"kind": "plane", "origin": [-R, 0, H], "u_axis": [1, 0, 0], "v_axis": [0, 1, 0]},
           "domain": [[0, 2 * R], [-R, R]], "loops": [{"kind": "edges", "edges": [coedge(2, True, line_uv([0, 0], [2 * R, 0])), coedge(3, True, rational_cap_curve(False))]}]}
    curved = {"surface": {"kind": "cylinder", "frame": {"origin": [0, 0, 0], "x_axis": [1, 0, 0], "y_axis": [0, 1, 0]}, "radius": R},
              "nurbs": {"kind": "rational_spline", "u_knots": KNOTS, "v_knots": [0, 0, H, H],
                        "homogeneous": [[[x * w, y * w, z * w, w] for z in [0, H]] for x, y, w in CTRL]},
              "domain": [[0, math.pi], [0, H]],
              "loops": [{"kind": "edges", "edges": [coedge(1, True, arc_uv(0)), coedge(4, True, line_uv([math.pi, 0], [math.pi, H])), coedge(3, False, arc_uv(H)), coedge(5, False, line_uv([0, 0], [0, H]))]}]}
    flat = {"surface": {"kind": "plane", "origin": [-R, 0, 0], "u_axis": [1, 0, 0], "v_axis": [0, 0, 1]},
            "domain": [[0, 2 * R], [0, H]],
            "loops": [{"kind": "edges", "edges": [coedge(0, True, line_uv([0, 0], [2 * R, 0])), coedge(5, True, line_uv([2 * R, 0], [2 * R, H])), coedge(2, False, line_uv([0, H], [2 * R, H])), coedge(4, False, line_uv([0, 0], [0, H]))]}]}
    faces = [bottom, top, curved, flat]
    brep = {"version": 4, "tolerance": TOL,
            "regions": [{"shells": [0], "void": False}, {"shells": [0], "void": False}],
            "shells": [{"kind": "faces", "faces": [{"face": i, "forward": True} for i in range(4)], "wires": []}],
            "faces": faces, "edges": edges, "vertices": vertices}
    records = {"system": "SCT direct-record probe", "bodies": [{"name": "HalfCylinder", "brep": brep, "face_origin": [0, 1, 2, 3]}]}
    feature = {"type": "import", "name": "R1.6 half-cylinder", "file": "half-cylinder.json", "step": "", "id": 1, "suppressed": False, "records": records, "body_names": ["HalfCylinder"]}
    commands = [
        {"command": "timeline.add", "params": {"feature": feature}},
        {"command": "model.faces", "params": {"body": "HalfCylinder"}},
        {"command": "model.edges", "params": {"body": "HalfCylinder"}},
        {"command": "timeline.compute_all", "params": {}},
        {"command": "inspect.measure", "params": {"bodies": ["HalfCylinder"]}},
        {"command": "file.save_as", "params": {"path": str(OUT / "R1.6-half-cylinder.sc"), "format": "container"}},
        {"command": "file.export", "params": {"bodies": ["HalfCylinder"], "path": str(OUT / "HalfCylinder.step"), "format": "step"}},
    ]
    (OUT / "R1.6-half-cylinder.json").write_text(json.dumps({"commands": commands}, indent=2) + "\n")
    selections = []
    for kind, count in (("face", len(faces)), ("edge", len(edges))):
        for index in range(count):
            selections.extend([
                {"command": "select.set", "params": {"items": [{"type": kind, "body": "HalfCylinder", "index": index}]}},
                {"command": "selection.get", "params": {}},
            ])
    (OUT / "R1.6-half-cylinder-selections.json").write_text(json.dumps({"commands": selections}, indent=2) + "\n")
    reopen = [
        {"command": "model.faces", "params": {"body": "HalfCylinder"}},
        {"command": "model.edges", "params": {"body": "HalfCylinder"}},
        {"command": "timeline.inspect", "params": {"feature": 1}},
        {"command": "inspect.measure", "params": {"bodies": ["HalfCylinder"]}},
    ]
    (OUT / "R1.6-half-cylinder-reopen.json").write_text(json.dumps({"commands": reopen}, indent=2) + "\n")


if __name__ == "__main__":
    main()
