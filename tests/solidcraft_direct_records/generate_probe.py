import json
import os
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
OUTPUT = REPOSITORY_ROOT / os.environ.get("SCT_DIRECT_RECORDS_BUILD", "build/solidcraft-direct-records")
OUTPUT.mkdir(parents=True, exist_ok=True)

FACE_SPECS = [
    ("bottom", [0, 1, 0], [1, 0, 0], [0, -1, 0]),
    ("top", [0, 0, 1], [1, 0, 0], [0, 1, 0]),
    ("front", [0, 0, 0], [1, 0, 0], [0, 0, 1]),
    ("back", [1, 1, 0], [-1, 0, 0], [0, 0, 1]),
    ("left", [0, 0, 0], [0, 0, 1], [0, 1, 0]),
    ("right", [1, 0, 0], [0, 1, 0], [0, 0, 1]),
]
UV_CORNERS = [(0, 0), (1, 0), (1, 1), (0, 1)]


def add(left, right):
    return [a + b for a, b in zip(left, right)]


def scale(factor, vector):
    return [factor * value for value in vector]


def face_point(face_spec, u, v):
    _, origin, u_axis, v_axis = face_spec
    return tuple(add(add(origin, scale(u, u_axis)), scale(v, v_axis)))


def make_records():
    vertices = []
    vertex_indices = {}
    edges = []
    edge_indices = {}
    faces = []

    for face_index, face_spec in enumerate(FACE_SPECS):
        corners = [face_point(face_spec, u, v) for u, v in UV_CORNERS]
        corner_indices = []
        for point in corners:
            if point not in vertex_indices:
                vertex_indices[point] = len(vertices)
                vertices.append({"point": list(point), "tolerance": 1e-8})
            corner_indices.append(vertex_indices[point])

        coedges = []
        for position, (uv_start, uv_end) in enumerate(
            zip(UV_CORNERS, UV_CORNERS[1:] + UV_CORNERS[:1])
        ):
            vertex_start = corner_indices[position]
            vertex_end = corner_indices[(position + 1) % len(corner_indices)]
            key = tuple(sorted((vertex_start, vertex_end)))

            if key not in edge_indices:
                edge_index = len(edges)
                edge_indices[key] = edge_index
                global_start, global_end = vertex_start, vertex_end
                edges.append(
                    {
                        "curve": {
                            "kind": "line",
                            "start": vertices[global_start]["point"],
                            "end": vertices[global_end]["point"],
                        },
                        "interval": [0.0, 1.0],
                        "vertices": [global_start, global_end],
                        "tolerance": 1e-8,
                        "uses": [],
                    }
                )
                forward = True
            else:
                edge_index = edge_indices[key]
                global_start, global_end = edges[edge_index]["vertices"]
                forward = vertex_start == global_start

            uv_curve = (uv_start, uv_end) if forward else (uv_end, uv_start)
            edges[edge_index]["uses"].append(
                {
                    "face": face_index,
                    "loop": 0,
                    "position": position,
                    "upper": not forward,
                }
            )
            coedges.append(
                {
                    "edge": edge_index,
                    "forward": forward,
                    "pcurve": {
                        "kind": "spline",
                        "knots": [0.0, 0.0, 1.0, 1.0],
                        "points": [list(uv_curve[0]), list(uv_curve[1])],
                    },
                }
            )

        _, origin, u_axis, v_axis = face_spec
        faces.append(
            {
                "surface": {
                    "kind": "plane",
                    "origin": origin,
                    "u_axis": u_axis,
                    "v_axis": v_axis,
                },
                "domain": [[0.0, 1.0], [0.0, 1.0]],
                "loops": [{"kind": "edges", "edges": coedges}],
            }
        )

    brep = {
        "version": 4,
        "tolerance": 1e-8,
        # A closed shell bounds the exterior region and the bounded material region.
        "regions": [{"shells": [0], "void": False}, {"shells": [0], "void": False}],
        "shells": [
            {
                "kind": "faces",
                "faces": [{"face": index, "forward": True} for index in range(6)],
                "wires": [],
            }
        ],
        "faces": faces,
        "edges": edges,
        "vertices": vertices,
    }
    return {"bodies": [{"name": "ProbeBody", "brep": brep, "face_origin": list(range(6))}], "system": "SCT direct-record probe"}


def scaled_records(records, factor):
    result = json.loads(json.dumps(records))
    brep = result["bodies"][0]["brep"]
    for vertex in brep["vertices"]:
        vertex["point"] = scale(factor, vertex["point"])
    for edge in brep["edges"]:
        edge["curve"]["start"] = scale(factor, edge["curve"]["start"])
        edge["curve"]["end"] = scale(factor, edge["curve"]["end"])
        edge["tolerance"] *= factor
    for face in brep["faces"]:
        surface = face["surface"]
        surface["origin"] = scale(factor, surface["origin"])
        surface["u_axis"] = scale(factor, surface["u_axis"])
        surface["v_axis"] = scale(factor, surface["v_axis"])
    brep["tolerance"] *= factor
    return result


def write_json(name, value):
    (OUTPUT / name).write_text(json.dumps(value, indent=2) + "\n")


def main():
    records = make_records()
    doubled = scaled_records(records, 2.0)
    write_json("records.json", records)
    write_json("records-v2.json", doubled)

    feature = {
        "type": "import",
        "name": "Probe direct records",
        "file": "synthetic-records.json",
        "step": "",
        "id": 1,
        "suppressed": False,
        "records": records,
        "body_names": ["ProbeBody"],
    }
    commands = [
        {"command": "timeline.add", "params": {"feature": feature}},
        {"command": "model.faces", "params": {"body": "ProbeBody"}},
        {"command": "model.edges", "params": {"body": "ProbeBody"}},
        {"command": "model.body_features", "params": {"body": "ProbeBody"}},
        {"command": "timeline.inspect", "params": {"feature": 1}},
        {"command": "select.set", "params": {"items": [{"type": "face", "body": "ProbeBody", "index": 1}]}},
        {"command": "selection.get", "params": {}},
        {"command": "select.clear", "params": {}},
        {"command": "select.set", "params": {"items": [{"type": "edge", "body": "ProbeBody", "index": 5}]}},
        {"command": "selection.get", "params": {}},
        {"command": "timeline.compute_all", "params": {}},
        {"command": "model.faces", "params": {"body": "ProbeBody"}},
        {"command": "timeline.edit", "params": {"feature": 1, "set": {"records": doubled}}},
        {"command": "model.faces", "params": {"body": "ProbeBody"}},
        {"command": "model.edges", "params": {"body": "ProbeBody"}},
        {"command": "select.set", "params": {"items": [{"type": "face", "body": "ProbeBody", "index": 1}]}},
        {"command": "selection.get", "params": {}},
        {"command": "select.clear", "params": {}},
        {"command": "select.set", "params": {"items": [{"type": "edge", "body": "ProbeBody", "index": 5}]}},
        {"command": "selection.get", "params": {}},
        {"command": "edit.undo", "params": {}},
        {"command": "model.faces", "params": {"body": "ProbeBody"}},
        {"command": "edit.redo", "params": {}},
        {"command": "model.faces", "params": {"body": "ProbeBody"}},
        {"command": "file.save_as", "params": {"path": str(OUTPUT / "record-import.sc"), "format": "container"}},
        {"command": "timeline.export_script", "params": {}},
    ]
    write_json("add-and-inspect.json", {"commands": commands})
    reopen_commands = [
        {"command": "model.faces", "params": {"body": "ProbeBody"}},
        {"command": "model.edges", "params": {"body": "ProbeBody"}},
        {"command": "model.body_features", "params": {"body": "ProbeBody"}},
        {"command": "select.set", "params": {"items": [{"type": "face", "body": "ProbeBody", "index": 1}]}},
        {"command": "selection.get", "params": {}},
        {"command": "select.clear", "params": {}},
        {"command": "select.set", "params": {"items": [{"type": "edge", "body": "ProbeBody", "index": 5}]}},
        {"command": "selection.get", "params": {}},
        {"command": "timeline.export_script", "params": {}},
    ]
    write_json("reopen-query.json", {"commands": reopen_commands})


if __name__ == "__main__":
    main()
