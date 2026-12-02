#!/usr/bin/env python3
"""Independent OCCT qualification of the native multiblock regression exports.

Generate the files with MULTIBLOCK_EXPORT_DIR while running the Rust
edge_treatment_multiblock tests, then run this script on that directory.
It reads the exported STEP without explicitly repairing or healing it. Raw
STEP edge-use checks precede import so importer corrections cannot hide an
orientation error. Volume and material probes use only analytic plate, bore,
fillet and chamfer formulas, independent of the Rust construction/report.

Requires the optional cadquery-ocp Python package. --names supports partial
diagnosis; the complete qualification uses the default five states.
"""

import argparse
from collections import defaultdict
from fractions import Fraction
import json
import math
from pathlib import Path
import re

import OCP
from OCP.BRep import BRep_Tool
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.gp import gp_Pnt
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import (
    TopAbs_EDGE, TopAbs_FACE, TopAbs_FORWARD, TopAbs_IN, TopAbs_OUT,
    TopAbs_REVERSED, TopAbs_SHELL, TopAbs_SOLID, TopAbs_VERTEX,
)
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.TopTools import TopTools_IndexedMapOfShape


STATES = ("source", "placed_source", "fillet", "chamfer", "twice")
SOURCE_VOLUME = (40 * 40 - math.pi * 5**2) * 12
# OCCT import assigns 1e-7 mm geometric tolerances. The Gauss/Kronrod
# convergence check resolves its residual volume error to about 4e-7 mm^3
# on the split source faces. This import threshold is separate from the
# native stored-map oracle, whose 2e-8 mm^3 threshold is unchanged.
STEP_VOLUME_TOLERANCE_MM3 = 1e-6


def shapes(shape, kind):
    explorer = TopExp_Explorer(shape, kind)
    while explorer.More():
        yield explorer.Current()
        explorer.Next()


def raw_edge_uses(path):
    uses = defaultdict(list)
    for edge, orientation in re.findall(
        r"ORIENTED_EDGE\([^;]*?,\s*#(\d+),\s*\.(T|F)\.\)",
        path.read_text(),
    ):
        uses[edge].append(orientation)
    assert uses, f"{path}: no native STEP directed edges"
    bad = {edge: senses for edge, senses in uses.items() if sorted(senses) != ["F", "T"]}
    assert not bad, f"{path}: raw STEP edge uses are not opposite: {bad}"
    return len(uses)


def stored_surface_controls(path, model_path=None):
    """Compare every raw STEP surface pole/weight with the native boundary.

    Decimal STEP values are parsed as exact fractions for this comparison;
    no OCCT importer or geometric sampling is involved. Four binary64 ulps
    allow integer-to-float conversion, division and decimal serialization.
    """
    model = json.loads((model_path or path.with_suffix(".json")).read_text())
    blocks = {block["id"]: block for block in model["blocks"]}
    native = {f'{face["feature"]}:{face["block"]}:{face["side"]}': face
              for face in model["design_faces"]}
    entities = dict(re.findall(r"#(\d+)\s*=\s*(.*?);", path.read_text(), re.DOTALL))
    faces = [re.fullmatch(r"ADVANCED_FACE\('([^']*)',\([^)]*\),#(\d+),\.(T|F)\.\)", value)
             for value in entities.values()]
    faces = [face for face in faces if face]
    assert {face[1] for face in faces} == set(native), "STEP/native face inventory mismatch"
    maximum_pole_error, maximum_weight_error = 0.0, 0.0
    for face in faces:
        native_face = native[face[1]]
        block = blocks[native_face["block"]]
        degrees = block["degrees"]
        axis = "uvw".index(native_face["side"][0])
        fixed = int(native_face["side"][1]) * degrees[axis]
        varying = [i for i in range(3) if i != axis]
        controls = []
        for first in range(degrees[varying[0]] + 1):
            for second in range(degrees[varying[1]] + 1):
                index = [0, 0, 0]
                index[axis], index[varying[0]], index[varying[1]] = fixed, first, second
                controls.append(block["controls"][(index[0] * (degrees[1] + 1) + index[1])
                                                   * (degrees[2] + 1) + index[2]])
        surface = entities[face[2]]
        poles = re.search(r"B_SPLINE_SURFACE\((\d+),(\d+),(\(.*?\)),\.UNSPECIFIED", surface)
        assert poles and [int(poles[1]), int(poles[2])] == [degrees[i] for i in varying]
        pole_ids = re.findall(r"#(\d+)", poles[3])
        weights = re.search(r"RATIONAL_B_SPLINE_SURFACE\((.*?)\)\s+REPRESENTATION_ITEM", surface)[1]
        weights = [Fraction(value) for value in weights.replace("(", "").replace(")", "").split(",")]
        assert len(pole_ids) == len(weights) == len(controls)
        gauge = max(control[3] for control in controls)
        for pole_id, weight, control in zip(pole_ids, weights, controls):
            coordinates = re.fullmatch(r"CARTESIAN_POINT\('[^']*',\(([^)]*)\)\)", entities[pole_id])[1]
            coordinates = [Fraction(value) for value in coordinates.split(",")]
            for axis, value in enumerate(coordinates):
                expected = Fraction(control[axis], control[3])
                error = float(abs(value - expected))
                maximum_pole_error = max(maximum_pole_error, error)
                assert error <= 4 * math.ulp(float(expected)), (face[1], "pole", error)
            expected_weight = Fraction(control[3], gauge)
            error = float(abs(weight - expected_weight))
            maximum_weight_error = max(maximum_weight_error, error)
            assert error <= 4 * math.ulp(float(expected_weight)), (face[1], "weight", error)
    return {"surface_count": len(faces), "maximum_pole_roundoff_mm": maximum_pole_error,
            "maximum_normalized_weight_roundoff": maximum_weight_error}


def profiles(name):
    if name == "fillet":
        return [(True, 0.25, False)]
    if name == "chamfer":
        return [(False, 0.25, False)]
    if name == "twice":
        return [(True, 0.25, False), (True, 0.05, True)]
    return []


def analytic_volume(name):
    removed = sum(
        40 * radius**2 * (1 - math.pi / 4 if fillet else 0.5)
        for fillet, radius, _ in profiles(name)
    )
    return (SOURCE_VOLUME - removed) * (8 if name == "placed_source" else 1)


def material_probes(name):
    probes = [
        ((1, 1, 1), True), ((39, 39, 11), True),
        ((-1, 20, 6), False), ((20, 20, 6), False), ((20, 20, 13), False),
    ]
    # The through-bore must retain its exact radius after either treatment.
    for index in range(16):
        angle = 2 * math.pi * index / 16
        for sign in (-1, 1):
            radius = 5 + sign * 0.001
            probes.append(((20 + radius * math.cos(angle),
                            20 + radius * math.sin(angle), 6), sign > 0))
    # Include the fan regions very close to both terminal planes. A corrected
    # central tile with untreated terminal wedges cannot pass these probes.
    positions = (0.001, 0.03, 0.1, 1, 5, 20, 35, 39, 39.9, 39.97, 39.999)
    for fillet, radius, opposite in profiles(name):
        for x in positions:
            for fraction in (0.05, 0.2, 0.5, 0.8, 0.95):
                depth = radius * fraction
                cut = (radius - math.sqrt(2 * radius * depth - depth**2)
                       if fillet else radius - depth)
                offset = min(radius * 0.005, cut / 4)
                for sign in (-1, 1):
                    y = cut + sign * offset
                    probes.append(((x, 40 - y if opposite else y, 12 - depth), sign > 0))
    if name == "placed_source":
        return [((2 * z + 7, 2 * y - 9, -2 * x + 4), inside)
                for (x, y, z), inside in probes]
    return probes


def check(directory, name):
    path = directory / f"{name}.step"
    raw_edges = raw_edge_uses(path)
    surface_controls = stored_surface_controls(path)
    reader = STEPControl_Reader()
    assert reader.ReadFile(str(path)) == IFSelect_RetDone, path
    assert reader.TransferRoots() == 1, path
    shape = reader.OneShape()
    solids = list(shapes(shape, TopAbs_SOLID))
    shells = list(shapes(shape, TopAbs_SHELL))
    assert len(solids) == len(shells) == 1, (name, len(solids), len(shells))
    assert shells[0].Closed() and BRepCheck_Analyzer(shape).IsValid(), name
    tolerances = {label: max(BRep_Tool.Tolerance_s(convert(item)) for item in shapes(shape, kind))
                  for label, kind, convert in (
                      ("face", TopAbs_FACE, TopoDS.Face_s),
                      ("edge", TopAbs_EDGE, TopoDS.Edge_s),
                      ("vertex", TopAbs_VERTEX, TopoDS.Vertex_s))}

    edge_map = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape, TopAbs_EDGE, edge_map)
    uses = defaultdict(list)
    for face in shapes(shape, TopAbs_FACE):
        for edge in shapes(face, TopAbs_EDGE):
            if not BRep_Tool.Degenerated_s(TopoDS.Edge_s(edge)):
                uses[edge_map.FindIndex(edge)].append(edge.Orientation())
    bad = {edge: [str(sense) for sense in senses]
           for edge, senses in uses.items()
           if len(senses) != 2 or set(senses) != {TopAbs_FORWARD, TopAbs_REVERSED}}
    assert not bad, (name, "imported edge uses are not opposite", bad)

    properties = GProp_GProps()
    estimated_relative_error = BRepGProp.VolumeProperties_s(
        shape, properties, 1e-14, True, False,
    )
    observed, expected = properties.Mass(), analytic_volume(name)
    kronrod = GProp_GProps()
    kronrod_estimated_error = BRepGProp.VolumePropertiesGK_s(
        shape, kronrod, 1e-12, True, True, False, False, False,
    )
    volume_scale = 8 if name == "placed_source" else 1
    assert abs(observed - kronrod.Mass()) < 2e-8 * volume_scale, (name, "quadrature unresolved")
    assert observed > 0 and abs(observed - expected) < STEP_VOLUME_TOLERANCE_MM3 * volume_scale, (
        name, "signed volume", observed, expected,
    )
    classifier = BRepClass3d_SolidClassifier(solids[0])
    probes = material_probes(name)
    for xyz, inside in probes:
        classifier.Perform(gp_Pnt(*xyz), 1e-8)
        expected_state = TopAbs_IN if inside else TopAbs_OUT
        assert classifier.State() == expected_state, (name, xyz, inside, classifier.State())
    return {
        "signed_volume_mm3": observed,
        "analytic_volume_mm3": expected,
        "absolute_volume_error_mm3": abs(observed - expected),
        "occt_estimated_relative_error": estimated_relative_error,
        "occt_gauss_requested_relative_error": 1e-14,
        "kronrod_signed_volume_mm3": kronrod.Mass(),
        "kronrod_estimated_relative_error": kronrod_estimated_error,
        "kronrod_requested_relative_error": 1e-12,
        "gauss_kronrod_difference_mm3": abs(observed - kronrod.Mass()),
        "volume_tolerance_mm3": STEP_VOLUME_TOLERANCE_MM3 * volume_scale,
        "maximum_import_tolerance_mm": tolerances,
        "raw_surface_control_comparison": surface_controls,
        "raw_step_edges_with_opposite_uses": raw_edges,
        "imported_edges_with_opposite_uses": len(uses),
        "material_probes": len(probes),
        "valid_closed_solid": True,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--names", nargs="+", choices=STATES, default=STATES)
    args = parser.parse_args()
    report = {
        "ocp_version": OCP.__version__,
        "complete": set(args.names) == set(STATES),
        "states": {name: check(args.directory, name) for name in args.names},
    }
    output = args.directory / "multiblock-step-oracle.json"
    output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
