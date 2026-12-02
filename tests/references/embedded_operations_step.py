#!/usr/bin/env python3
"""Independent STEP oracle for the named embedded-parent plate workflow.

Run the public named-perforated-plate Rust workflow first. This checker reads
the actual source recipe and requested edit history, never its expected-volume
or error reports. Replacing an edit on the same design edge replaces its area
loss. Analytic material probes additionally check the requested asymmetric
chamfer orientation and all three later fillets near both terminal caps.

The known witness is an axis-aligned rectangular plate with one exact rational
circular through bore. The source circle equation is verified independently
from its quadratic homogeneous controls using Fraction polynomial arithmetic.
Requires optional cadquery-ocp. No explicit healing or sewing is performed.
"""

import argparse
from collections import defaultdict
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import OCP
from OCP.Bnd import Bnd_Box
from OCP.BRep import BRep_Tool
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepGProp import BRepGProp
from OCP.BRepTools import BRepTools
from OCP.GProp import GProp_GProps
from OCP.gp import gp_Pnt, gp_Vec
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import (
    TopAbs_EDGE, TopAbs_FACE, TopAbs_FORWARD, TopAbs_IN, TopAbs_OUT,
    TopAbs_REVERSED, TopAbs_SHELL, TopAbs_SOLID, TopAbs_VERTEX, TopAbs_WIRE,
)
from OCP.TopExp import TopExp
from OCP.TopoDS import TopoDS
from OCP.TopTools import TopTools_IndexedMapOfShape

import multiblock_step_oracle as independent


STATES = ("prepared", "state-0", "state-1", "state-2", "state-3")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def product(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, left in enumerate(a):
        for j, right in enumerate(b):
            out[i + j] += left * right
    return out


def source_geometry(envelope):
    recipe = envelope["source_model"]["source_recipe_v2"]
    vertices = recipe["outer"]["vertices"]
    x0, y0 = vertices[0]
    x1, y1 = vertices[2]
    assert vertices == [[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
    height = recipe["height_mm"]
    assert x1 > x0 and y1 > y0 and height > 0
    assert len(recipe["operations"]) == 1
    bore = recipe["operations"][0]
    assert bore["operation"] == "remove" and bore["z_interval_mm"] == [0, height]
    assert len(bore["nurbs_entities"]) == 1
    curve = bore["nurbs_entities"][0]
    assert curve["degree"] == 2 and len(curve["controls"]) == 9
    knots = curve["knots"]
    assert (len(knots) == 12 and knots[0] == knots[1] == knots[2]
            and knots[3] == knots[4] and knots[5] == knots[6]
            and knots[7] == knots[8] and knots[9] == knots[10] == knots[11])
    assert all(knots[a] < knots[b] for a, b in [(2, 3), (4, 5), (6, 7), (8, 9)])
    h = [[Fraction(value) for value in p] for p in curve["controls"]]
    p = [(v[0] / v[2], v[1] / v[2]) for v in h]
    center = tuple((p[0][i] + p[4][i]) / 2 for i in range(2))
    radius = p[0][0] - center[0]
    assert radius > 0 and p[0] == p[8]
    assert [p[i] for i in (0, 2, 4, 6)] == [
        (center[0] + radius, center[1]), (center[0], center[1] + radius),
        (center[0] - radius, center[1]), (center[0], center[1] - radius),
    ]
    # Every source span must satisfy the exact circle polynomial identity.
    for start in range(0, 8, 2):
        net = h[start:start + 3]
        power = [[net[0][i], 2 * (net[1][i] - net[0][i]),
                  net[0][i] - 2 * net[1][i] + net[2][i]] for i in range(3)]
        shifted = [[power[axis][j] - center[axis] * power[2][j]
                    for j in range(3)] for axis in range(2)]
        xx, yy, ww = product(shifted[0], shifted[0]), product(shifted[1], shifted[1]), product(power[2], power[2])
        assert all(x + y == radius * radius * w for x, y, w in zip(xx, yy, ww))
    return {"vertices": vertices, "entities": recipe["outer"]["entity_ids"],
            "height": float(height), "center": tuple(map(float, center)),
            "radius": float(radius), "bounds": [x0, x1, y0, y1, 0, height]}


def active_edits(envelope, source):
    active = {}
    vertices, entities = source["vertices"], source["entities"]
    for request in envelope["operations"]:
        selection = request["selection"]
        assert selection["kind"] == "edge" and selection["piece_index"] == 0
        pair = [json.loads(face) for face in selection["adjacent_design_faces"]]
        assert all(face[1] == "lateral" for face in pair)
        indices = [entities.index(face[2]) for face in pair]
        segments = [[i, (i + 1) % 4] for i in indices]
        shared = set(segments[0]).intersection(segments[1])
        assert len(shared) == 1
        vertex = shared.pop()
        corner = vertices[vertex]
        directions = []
        for segment in segments:
            other = vertices[next(i for i in segment if i != vertex)]
            delta = [other[i] - corner[i] for i in range(2)]
            length = math.hypot(*delta)
            directions.append([v / length for v in delta])
        assert sum(a * b for a, b in zip(*directions)) == 0
        operation = request["operation"]
        sizes = [float(Fraction(*value)) for value in operation["sizes_mm"]]
        assert all(v > 0 for v in sizes)
        assert ((operation["kind"] == "chamfer" and len(sizes) == 2)
                or (operation["kind"] == "fillet" and len(sizes) == 1))
        # History changes on the same source edge replace that edge's edit.
        active[vertex] = {"kind": operation["kind"], "sizes": sizes,
                          "corner": corner, "directions": directions}
    return active


def analytic_volume(source, edits):
    x0, x1, y0, y1, _, h = source["bounds"]
    area = (x1 - x0) * (y1 - y0) - math.pi * source["radius"] ** 2
    for edit in edits.values():
        sizes = edit["sizes"]
        area -= sizes[0] * sizes[1] / 2 if edit["kind"] == "chamfer" else sizes[0] ** 2 * (1 - math.pi / 4)
    return area * h


def material_probes(source, edits):
    x0, x1, y0, y1, _, h = source["bounds"]
    cx, cy = source["center"]
    probes = [((x0 + 1, y0 + 1, h / 2), True),
              ((x1 - 1, y1 - 1, h / 2), True),
              ((x0 - 1, cy, h / 2), False), ((cx, cy, h / 2), False),
              ((x0 + 1, y0 + 1, h + 1), False)]
    for index in range(16):
        angle = 2 * math.pi * index / 16
        for sign in (-1, 1):
            radius = source["radius"] + sign * .001
            probes.append(((cx + radius * math.cos(angle), cy + radius * math.sin(angle), h / 2), sign > 0))
    for vertex, corner in enumerate(source["vertices"]):
        if vertex not in edits:
            probes.append(((corner[0] + (.001 if corner[0] == x0 else -.001),
                            corner[1] + (.001 if corner[1] == y0 else -.001), h / 2), True))
    for edit in edits.values():
        first, second = edit["directions"]
        size = edit["sizes"][0]
        for z in (.001, .01, .1, h / 4, h / 2, 3 * h / 4, h - .1, h - .01, h - .001):
            for fraction in (.05, .2, .5, .8, .95):
                along = size * fraction
                cut = (edit["sizes"][1] * (1 - fraction) if edit["kind"] == "chamfer"
                       else size - math.sqrt(2 * size * along - along * along))
                offset = min(size * .005, cut / 4)
                for sign in (-1, 1):
                    across = cut + sign * offset
                    xy = [edit["corner"][i] + first[i] * along + second[i] * across for i in range(2)]
                    probes.append(((xy[0], xy[1], z), sign > 0))
    return probes


def rectangular_faces(shape):
    """Check imported trimming wires against their full support rectangles.

    This witness exports untrimmed tensor faces. UVBounds alone cannot prove
    that: inspect each actual imported pcurve, require a straight iso-line,
    and check single interval coverage of all four support sides within the
    1e-10 UV import tolerance. This floating-point readback check is distinct
    from the native exact certificates.
    Unknown pcurve types are deliberately refused by this independent oracle.
    """
    result, maximum_error, pcurves = [], 0.0, 0
    tolerance = 1e-10
    for raw_face in independent.shapes(shape, TopAbs_FACE):
        face = TopoDS.Face_s(raw_face)
        assert len(list(independent.shapes(face, TopAbs_WIRE))) == 1
        surface = BRep_Tool.Surface_s(face)
        bounds = surface.Bounds()
        assert all(abs(a - b) <= tolerance for a, b in zip(BRepTools.UVBounds_s(face), bounds))
        sides = {(axis, upper): [] for axis in (0, 1) for upper in (False, True)}
        for raw_edge in independent.shapes(face, TopAbs_EDGE):
            edge = TopoDS.Edge_s(raw_edge)
            curve = BRep_Tool.CurveOnSurface_s(edge, face, 0., 0.)
            assert curve.DynamicType().Name() == "Geom2d_Line", curve.DynamicType().Name()
            start, end = BRep_Tool.Range_s(edge, face)
            a, b = curve.Value(start).Coord(), curve.Value(end).Coord()
            direction = curve.Direction().Coord()
            matches = []
            for axis, upper in sides:
                boundary = bounds[2 * axis + int(upper)]
                error = max(abs(a[axis] - boundary), abs(b[axis] - boundary), abs(direction[axis]))
                if error <= tolerance:
                    matches.append((axis, upper, error))
            assert len(matches) == 1, (a, b, bounds)
            axis, upper, error = matches[0]
            maximum_error = max(maximum_error, error)
            low, high = sorted((a[1 - axis], b[1 - axis]))
            assert high - low > tolerance
            sides[axis, upper].append((low, high))
            pcurves += 1
        for (axis, _), intervals in sides.items():
            assert intervals
            cursor = bounds[2 * (1 - axis)]
            for low, high in sorted(intervals):
                maximum_error = max(maximum_error, abs(low - cursor))
                assert abs(low - cursor) <= tolerance, "UV side gap or overlap"
                cursor = high
            maximum_error = max(maximum_error, abs(cursor - bounds[2 * (1 - axis) + 1]))
            assert abs(cursor - bounds[2 * (1 - axis) + 1]) <= tolerance
        assert face.Orientation() in (TopAbs_FORWARD, TopAbs_REVERSED)
        result.append((surface, bounds, 1 if face.Orientation() == TopAbs_FORWARD else -1))
    return result, {"full_tensor_faces": len(result), "straight_iso_pcurves": pcurves,
                    "maximum_uv_limit_error": maximum_error, "uv_tolerance": tolerance}


def surface_gauss_volume(faces, origin, order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    nodes, weights = (nodes + 1) / 2, weights / 2
    face_integrals = []
    for surface, (u0, u1, v0, v1), sign in faces:
        point, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
        terms = []
        for u, wu in zip(nodes, weights):
            for v, wv in zip(nodes, weights):
                surface.D1(float(u0 + (u1 - u0) * u), float(v0 + (v1 - v0) * v), point, du, dv)
                normal = du.Crossed(dv)
                value = ((point.X() - origin[0]) * normal.X()
                         + (point.Y() - origin[1]) * normal.Y()
                         + (point.Z() - origin[2]) * normal.Z())
                terms.append(value * float(wu * wv))
        face_integrals.append(sign * (u1 - u0) * (v1 - v0) * math.fsum(terms) / 3)
    return math.fsum(face_integrals)


def check(directory, name, source, repeat):
    path = directory / (name + ".step")
    view = directory / (name + ".view.json")
    envelope_path = directory / (name + ".json")
    envelope = json.loads(envelope_path.read_text())
    expected_count = 0 if name == "prepared" else int(name.split("-")[1]) + 1
    assert len(envelope["operations"]) == expected_count
    assert [r["operation"]["kind"] for r in envelope["operations"]] == ["chamfer", "fillet", "fillet", "fillet"][:expected_count]
    assert source_geometry(envelope) == source
    edits = active_edits(envelope, source)
    assert len(edits) == min(expected_count, 3)
    expected = analytic_volume(source, edits)
    original_hashes = {"step": digest(path), "view": digest(view), "envelope": digest(envelope_path)}
    raw_edges = independent.raw_edge_uses(path)
    surface_controls = independent.stored_surface_controls(path, view)
    reader = STEPControl_Reader()
    assert reader.ReadFile(str(path)) == IFSelect_RetDone
    assert reader.TransferRoots() == 1
    shape = reader.OneShape()
    solids = list(independent.shapes(shape, TopAbs_SOLID))
    shells = list(independent.shapes(shape, TopAbs_SHELL))
    assert len(solids) == len(shells) == 1 and shells[0].Closed()
    assert BRepCheck_Analyzer(shape).IsValid(), name
    tolerances = {label: max(BRep_Tool.Tolerance_s(convert(item)) for item in independent.shapes(shape, kind))
                  for label, kind, convert in (("face", TopAbs_FACE, TopoDS.Face_s),
                                               ("edge", TopAbs_EDGE, TopoDS.Edge_s),
                                               ("vertex", TopAbs_VERTEX, TopoDS.Vertex_s))}
    edge_map = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape, TopAbs_EDGE, edge_map)
    uses = defaultdict(list)
    for face in independent.shapes(shape, TopAbs_FACE):
        for edge in independent.shapes(face, TopAbs_EDGE):
            if not BRep_Tool.Degenerated_s(TopoDS.Edge_s(edge)):
                uses[edge_map.FindIndex(edge)].append(edge.Orientation())
    assert all(len(senses) == 2 and set(senses) == {TopAbs_FORWARD, TopAbs_REVERSED} for senses in uses.values())
    properties, kronrod = GProp_GProps(), GProp_GProps()
    estimated = BRepGProp.VolumeProperties_s(shape, properties, 1e-14, True, False)
    estimated_gk = BRepGProp.VolumePropertiesGK_s(shape, kronrod, 1e-12, True, True, False, False, False)
    faces, uv_proof = rectangular_faces(shape)
    origin = [(source["bounds"][2 * i] + source["bounds"][2 * i + 1]) / 2 for i in range(3)]
    coarse_volume = surface_gauss_volume(faces, origin, 24)
    volume = surface_gauss_volume(faces, origin, 40)
    assert abs(volume - coarse_volume) < 2e-8, (name, "surface quadrature unresolved")
    assert abs(volume - kronrod.Mass()) < 2e-8, (name, "quadrature unresolved")
    assert volume > 0 and abs(volume - expected) < independent.STEP_VOLUME_TOLERANCE_MM3, (name, volume, expected)
    box = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape, box, False, False)
    xmin, ymin, zmin, xmax, ymax, zmax = box.Get()
    bounds = [xmin, xmax, ymin, ymax, zmin, zmax]
    assert all(abs(a - b) <= 1e-6 for a, b in zip(bounds, source["bounds"])), (name, bounds)
    classifier = BRepClass3d_SolidClassifier(solids[0])
    probes = material_probes(source, edits)
    for xyz, inside in probes:
        classifier.Perform(gp_Pnt(*xyz), 1e-8)
        assert classifier.State() == (TopAbs_IN if inside else TopAbs_OUT), (name, xyz, inside, classifier.State())
    assert original_hashes == {"step": digest(path), "view": digest(view), "envelope": digest(envelope_path)}, "exports changed during readback"
    return {"state": name, "repeat": repeat, "valid_closed_solid": True,
            "active_edits": len(edits), "signed_volume_mm3": volume,
            "analytic_volume_mm3": expected, "absolute_volume_error_mm3": abs(volume - expected),
            "volume_tolerance_mm3": independent.STEP_VOLUME_TOLERANCE_MM3,
            "surface_gauss_order": 40, "surface_gauss_coarse_order": 24,
            "surface_gauss_coarse_volume_mm3": coarse_volume,
            "surface_gauss_order_difference_mm3": abs(volume - coarse_volume),
            "kronrod_signed_volume_mm3": kronrod.Mass(), "gauss_kronrod_difference_mm3": abs(volume - kronrod.Mass()),
            "diagnostic_occt_adaptive_gauss_volume_mm3": properties.Mass(),
            "diagnostic_occt_adaptive_gauss_estimated_relative_error": estimated,
            "diagnostic_occt_adaptive_gauss_absolute_error_mm3": abs(properties.Mass() - expected),
            "kronrod_estimated_relative_error": estimated_gk, "imported_uv_rectangles": uv_proof,
            "maximum_import_tolerance_mm": tolerances, "bounds_mm": bounds,
            "raw_surface_control_comparison": surface_controls, "raw_step_edges_with_opposite_uses": raw_edges,
            "imported_edges_with_opposite_uses": len(uses), "material_probes": len(probes),
            "sha256": original_hashes}


def adaptive_gauss_diagnostic(directory, source):
    """Retain the failed OCCT adaptive integrator instead of relaxing its gate."""
    records = []
    for name in ("state-1", "state-2", "state-3"):
        path = directory / (name + ".step")
        envelope = json.loads((directory / (name + ".json")).read_text())
        expected = analytic_volume(source, active_edits(envelope, source))
        reader = STEPControl_Reader()
        assert reader.ReadFile(str(path)) == IFSelect_RetDone
        assert reader.TransferRoots() == 1
        shape = reader.OneShape()
        for epsilon in (1e-10, 1e-12, 1e-14):
            adaptive, kronrod = GProp_GProps(), GProp_GProps()
            estimate = BRepGProp.VolumeProperties_s(shape, adaptive, epsilon, True, False)
            estimate_gk = BRepGProp.VolumePropertiesGK_s(shape, kronrod, epsilon, True, True, False, False, False)
            records.append({"state": name, "step_sha256": digest(path), "requested_relative_error": epsilon,
                            "analytic_volume_mm3": expected, "adaptive_gauss_volume_mm3": adaptive.Mass(),
                            "adaptive_gauss_absolute_error_mm3": abs(adaptive.Mass() - expected),
                            "adaptive_gauss_estimated_relative_error": estimate,
                            "kronrod_volume_mm3": kronrod.Mass(), "kronrod_absolute_error_mm3": abs(kronrod.Mass() - expected),
                            "kronrod_estimated_relative_error": estimate_gk})
    return {"scope": "preserved failed adaptive Gauss diagnostic; qualification uses surface tensor Gauss and Kronrod",
            "records": records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    assert args.repeats > 0
    source = source_geometry(json.loads((args.directory / "prepared.json").read_text()))
    report = {"ocp_version": OCP.__version__, "scope": "public embedded-parent operations; independent STEP readback",
              "source": source, "states": []}
    for repeat in range(args.repeats):
        for state in STATES:
            report["states"].append(check(args.directory, state, source, repeat))
    report["adaptive_gauss_diagnostic"] = adaptive_gauss_diagnostic(args.directory, source)
    (args.directory / "ocp-verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"states_checked": len(report["states"]), "all_valid_closed": True,
                      "maximum_volume_error_mm3": max(r["absolute_volume_error_mm3"] for r in report["states"])}))


if __name__ == "__main__":
    main()
