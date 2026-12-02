#!/usr/bin/env python3
"""UNQUALIFIED CHECKPOINT: independent STEP readback for curved-rim states.

This script has not been executed or qualified. Rust tests currently export
only named circular-bore .json and .step states when CURVED_RIM_EXPORT_DIR is
set. The .reference.json writer, PH/source/repetition exports, and a complete
readback run remain unfinished. This file is preserved as work in progress.

Reference parameters describe the analytic source and requested operations;
no production volume, certificate, or map evaluation is used to obtain
expected measurements.

Requires cadquery-ocp. No shape healing or repair is requested. Raw directed
edge uses and every exported surface pole/weight are checked before import.
"""

import argparse
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path

import OCP
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.gp import gp_Pnt
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_IN, TopAbs_OUT, TopAbs_SHELL, TopAbs_SOLID

from multiblock_step_oracle import raw_edge_uses, shapes, stored_surface_controls


VOLUME_TOLERANCE_MM3 = 1e-6
BOUNDING_BOX_TOLERANCE_MM = 1e-6


def affine(reference):
    transform = reference.get("transform", {})
    denominator = transform.get("denominator", 1)
    matrix = [[Fraction(value, denominator) for value in row]
              for row in transform.get("matrix", [[1, 0, 0], [0, 1, 0], [0, 0, 1]])]
    translation = [Fraction(value, denominator)
                   for value in transform.get("translation", [0, 0, 0])]
    a, b, c = matrix
    determinant = (a[0] * (b[1]*c[2]-b[2]*c[1])
                   - a[1] * (b[0]*c[2]-b[2]*c[0])
                   + a[2] * (b[0]*c[1]-b[1]*c[0]))
    assert determinant > 0
    def point(xyz):
        return tuple(float(translation[row]) + sum(float(matrix[row][column])*xyz[column]
                     for column in range(3)) for row in range(3))
    return point, float(determinant)


def size(operation):
    value = operation["size"]
    return value[0] / value[1]


def section(operation):
    d = size(operation)
    if operation["fillet"]:
        return d*d*(1-math.pi/4), d**3*(5/6-math.pi/4)
    return d*d/2, d**3/6


def analytic_volume(reference):
    kind, height = reference["kind"], reference["height"]
    if kind == "circular_outer":
        area = math.pi * reference["radius"]**2
        perimeter, sign = 2*math.pi*reference["radius"], -1
    elif kind == "circular_bore":
        area = reference["width"]*reference["depth"] - math.pi*reference["radius"]**2
        perimeter, sign = 2*math.pi*reference["radius"], 1
    elif kind == "ph_bore":
        s = reference["curve_scale"]
        area = reference["width"]*reference["depth"] - 101/5*s*s
        perimeter, sign = 16*s, 1
    else:
        raise AssertionError(f"unrecognized analytic reference {kind}")
    removed = sum(perimeter*a + sign*2*math.pi*m
                  for a, m in map(section, reference["operations"]))
    return (area*height-removed)*affine(reference)[1]


def analytic_bounds(reference):
    if reference["kind"] == "circular_outer":
        x, y = reference["center"]
        r = reference["radius"]
        bounds = [(x-r, x+r), (y-r, y+r), (0, reference["height"])]
        # Only axis permutations/scales are submitted for this outer witness.
        matrix = reference.get("transform", {}).get("matrix", [[1,0,0],[0,1,0],[0,0,1]])
        assert all(sum(value != 0 for value in row) == 1 for row in matrix)
    else:
        bounds = [(0, reference["width"]), (0, reference["depth"]), (0, reference["height"])]
    transform, _ = affine(reference)
    corners = [transform(point) for point in itertools.product(*bounds)]
    return tuple(min(point[axis] for point in corners) for axis in range(3)) + tuple(
        max(point[axis] for point in corners) for axis in range(3))


def profile_points(reference):
    """Yield analytic wall points and material-side unit normals in the section."""
    if reference["kind"] != "ph_bore":
        cx, cy = reference["center"]
        radius = reference["radius"]
        sign = -1 if reference["kind"] == "circular_outer" else 1
        for index in range(24):
            angle = 2*math.pi*(index+0.173)/24
            unit = math.cos(angle), math.sin(angle)
            yield (cx+radius*unit[0], cy+radius*unit[1]), (sign*unit[0], sign*unit[1])
        return
    s = reference["curve_scale"]
    translation = reference["curve_translation"]
    starts = [(0,0), (2,3), (-1,5), (-3,2)]
    def rotate(xy, quarter):
        x, y = xy
        for _ in range(quarter):
            x, y = -y, x
        return x, y
    for quarter, start in enumerate(starts):
        for t in [0.05, 0.25, 0.5, 0.75, 0.95]:
            local = rotate((3*t-t**3, 3*t*t), quarter)
            point = tuple(translation[i] + s*(start[i]+local[i]) for i in range(2))
            normal = rotate((2*t/(1+t*t), (t*t-1)/(1+t*t)), quarter)
            yield point, normal


def material_probes(reference):
    transform, _ = affine(reference)
    height = reference["height"]
    probes = []
    for wall, normal in profile_points(reference):
        for sign in [-1, 1]:
            probes.append((transform((wall[0]+sign*0.001*normal[0],
                                      wall[1]+sign*0.001*normal[1], height/2)), sign > 0))
        for operation in reference["operations"]:
            d = size(operation)
            for fraction in [0.05, 0.2, 0.5, 0.8, 0.95]:
                b = d*fraction
                cut = d-math.sqrt(2*d*b-b*b) if operation["fillet"] else d-b
                delta = min(d*0.005, cut/4)
                z = height-b if operation["upper"] else b
                for sign in [-1, 1]:
                    a = cut + sign*delta
                    probes.append((transform((wall[0]+a*normal[0], wall[1]+a*normal[1], z)), sign > 0))
    return probes


def check(directory, name):
    path = directory / f"{name}.step"
    reference = json.loads((directory / f"{name}.reference.json").read_text())
    raw_edges = raw_edge_uses(path)
    controls = stored_surface_controls(path)
    reader = STEPControl_Reader()
    assert reader.ReadFile(str(path)) == IFSelect_RetDone, name
    assert reader.TransferRoots() == 1, name
    shape = reader.OneShape()
    solids, shells = list(shapes(shape, TopAbs_SOLID)), list(shapes(shape, TopAbs_SHELL))
    assert len(solids) == len(shells) == 1, (name, len(solids), len(shells))
    assert shells[0].Closed() and BRepCheck_Analyzer(shape).IsValid(), name
    gauss, kronrod = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, gauss, 1e-14, True, False)
    BRepGProp.VolumePropertiesGK_s(shape, kronrod, 1e-12, True, True, False, False, False)
    expected, volume_scale = analytic_volume(reference), affine(reference)[1]
    difference = abs(gauss.Mass()-kronrod.Mass())
    assert difference < 2e-8*volume_scale, (name, "unresolved volume quadrature", difference)
    error = abs(gauss.Mass()-expected)
    assert gauss.Mass() > 0 and error < VOLUME_TOLERANCE_MM3*volume_scale, (name, gauss.Mass(), expected, error)
    box = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape, box, False, False)
    observed_bounds, expected_bounds = tuple(box.Get()), analytic_bounds(reference)
    bound_error = max(abs(a-b) for a, b in zip(observed_bounds, expected_bounds))
    assert bound_error < BOUNDING_BOX_TOLERANCE_MM*volume_scale**(1/3), (name, observed_bounds, expected_bounds)
    classifier = BRepClass3d_SolidClassifier(solids[0])
    probes = material_probes(reference)
    for point, inside in probes:
        classifier.Perform(gp_Pnt(*point), 1e-8)
        assert classifier.State() == (TopAbs_IN if inside else TopAbs_OUT), (name, point, inside, classifier.State())
    return {
        "valid_closed_solids": len(solids), "closed_shells": len(shells),
        "signed_volume_mm3": gauss.Mass(), "analytic_volume_mm3": expected,
        "absolute_volume_error_mm3": error,
        "volume_tolerance_mm3": VOLUME_TOLERANCE_MM3*volume_scale,
        "gauss_kronrod_difference_mm3": difference,
        "bounding_box_mm": observed_bounds, "analytic_bounding_box_mm": expected_bounds,
        "maximum_bounding_box_error_mm": bound_error,
        "raw_edges_with_opposite_uses": raw_edges,
        "raw_surface_control_comparison": controls, "material_probes": len(probes),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--names", nargs="+")
    args = parser.parse_args()
    names = args.names or sorted(path.name.removesuffix(".reference.json")
                                for path in args.directory.glob("*.reference.json"))
    assert names, "no exported analytic reference states found"
    report = {"ocp_version": OCP.__version__, "states": {}, "complete": False}
    output = args.directory / "curved-rim-step-oracle.json"
    try:
        for name in names:
            print(f"checking {name}", flush=True)
            report["states"][name] = check(args.directory, name)
            output.write_text(json.dumps(report, indent=2)+"\n")
        report["complete"] = True
    finally:
        output.write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
