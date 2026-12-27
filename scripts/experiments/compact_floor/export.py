"""Lossless up to roundoff for the geometry and displacement of a saved cubic solve.
Uses knot insertion on homogeneous coefficients. No stress values are attached.
Run inside etude with VTK and the numerical dependencies of study.py.
"""

import json
import sys
from itertools import product
from pathlib import Path

import numpy as np
from scipy.interpolate import BSpline
from vtkmodules.util.numpy_support import (
    numpy_to_vtk,
    numpy_to_vtkIdTypeArray,
    vtk_to_numpy,
)
from vtkmodules.vtkCommonCore import reference, vtkPoints
from vtkmodules.vtkCommonDataModel import (
    vtkBezierHexahedron as Hex,
)
from vtkmodules.vtkCommonDataModel import (
    vtkCellArray,
    vtkUnstructuredGrid,
)
from vtkmodules.vtkFiltersGeometry import vtkDataSetSurfaceFilter
from vtkmodules.vtkIOXML import (
    vtkXMLUnstructuredGridReader,
    vtkXMLUnstructuredGridWriter,
)

from spline import product3, read_chart
from study import basis_grid, knots, lift, material


def array(name, a):
    v = numpy_to_vtk(np.ascontiguousarray(a), deep=True)
    v.SetName(name)
    return v


def split(H, axis, knots):
    fun = BSpline(knots, np.eye(len(knots) - 4), 3)
    for x in knots[4:-4]:
        fun = fun.insert_knot(x, 2)
    return np.moveaxis(np.tensordot(fun.c, H, axes=([1], [axis])), 0, axis)


def geometry(body):
    grid = [basis_grid([], 5) for i in range(3)]
    for p in body["parents"]:
        seq = list(map(knots, p["knots"]))
        cells = [list(zip(np.unique(t), np.unique(t)[1:])) for t in seq]
        for bounds in product(*cells):
            P = product3(
                *(lift(t, g, *b) for t, g, b in zip(seq, grid, bounds))
            ) @ np.array(p["controls"], float)
            yield P, grid, p["id"], bounds


def write(level):
    body = json.load(open("compact.body.json"))
    parent = {p["id"]: k for k, p in enumerate(body["parents"])}
    cad = level == "cad"
    if cad:
        charts = list(geometry(body))
        u = np.zeros((64 * len(charts), 3))
    else:
        charts = list(material(body, int(level.split("-")[2]), 5))
        u = np.load(level + ".npz")["v"]
    vertices = []
    spans = []
    patches = []
    expected = []
    count = start = 0
    rng = np.random.default_rng(20261227)
    perm = np.argsort(
        [Hex.PointIndexFromIJK(*ijk, (3, 3, 3)) for ijk in product(range(4), repeat=3)]
    )
    for P, grid, tag, bounds in charts:
        v = u[start : start + len(P)]
        start += len(P)
        H = np.column_stack([P, v * P[:, 3:]])
        H = H.reshape(*(len(a[-1].c) for a in grid), 7)
        seq = [a[-1].t for a in grid]
        for k, t in enumerate(seq):
            H = split(H, k, t)
        labels = count + np.arange(H.size // 7).reshape(H.shape[:3])
        count += labels.size
        H = H.reshape(-1, 7)
        vertices.append(
            np.column_stack([H[:, :3] / H[:, 3:4], H[:, 3], H[:, 4:] / H[:, 3:4]])
        )
        stations = []
        ts = list(map(np.unique, seq))
        for sub in product(*(range(len(t) - 1) for t in ts)):
            box = tuple(slice(3 * a, 3 * a + 4) for a in sub)
            spans.append(labels[box].ravel()[perm])
            patches.append(parent[tag])
            stations.append([t[j : j + 2] for t, j in zip(ts, sub)])
        samples = rng.uniform(0.02, 0.98, (len(stations), 3))
        lo, hi = np.array(stations).transpose(2, 0, 1)
        X, _, U, _, _ = read_chart(P, grid, v, lo + (hi - lo) * samples, 70000, 0.33)
        expected.extend(zip(samples, X, U))
    assert start == len(u)
    assert len(set(patches)) == len(parent)

    nodes = np.concatenate(vertices)
    vtk = vtkUnstructuredGrid()
    points = vtkPoints()
    points.SetData(array("control_points", nodes[:, :3]))
    vtk.SetPoints(points)
    cells = vtkCellArray()
    cells.SetData(
        64,
        numpy_to_vtkIdTypeArray(
            np.stack(spans).reshape(-1).astype(np.int64), deep=True
        ),
    )
    vtk.SetCells(Hex().GetCellType(), cells)
    vtk.GetPointData().SetRationalWeights(array("RationalWeights", nodes[:, 3]))
    if not cad:
        vtk.GetPointData().SetVectors(array("u_mm", nodes[:, 4:]))
    vtk.GetCellData().SetHigherOrderDegrees(
        array("HigherOrderDegrees", np.full((len(spans), 3), 3, dtype=np.int32))
    )
    vtk.GetCellData().SetScalars(array("patch", np.array(patches, dtype=np.int32)))
    name = level + "-bezier.vtu"
    w = vtkXMLUnstructuredGridWriter()
    w.SetInputData(vtk)
    w.SetFileName(name)
    assert w.Write()
    r = vtkXMLUnstructuredGridReader()
    r.SetFileName(name)
    r.Update()
    out = r.GetOutput()
    assert out.GetNumberOfCells() == len(expected)
    assert out.GetPointData().GetRationalWeights() is not None
    ctrl = (
        np.zeros_like(nodes[:, :3])
        if cad
        else vtk_to_numpy(out.GetPointData().GetVectors())
    )
    error = du = 0.0
    nonunit = 0
    for j, (coords, X, U) in enumerate(expected):
        cell = out.GetCell(j)
        assert cell.GetClassName() == "vtkBezierHexahedron"
        x = [0.0] * 3
        b = [0.0] * 64
        cell.EvaluateLocation(reference(0), coords, x, b)
        assert abs(sum(b) - 1) < 1e-10
        nonunit += int(np.ptp(vtk_to_numpy(cell.GetRationalWeights())) > 1.0e-10)
        ids = [cell.GetPointId(k) for k in range(64)]
        error = max(error, np.linalg.norm(X - x))
        du = max(du, np.linalg.norm(U - np.array(b) @ ctrl[ids]))
    report = dict(
        name=name,
        spans=len(spans),
        nonunit=nonunit,
        control_points=len(nodes),
        max_delta_xyz_mm=float(error),
        max_delta_u_mm=float(du),
    )
    print(report, flush=True)
    assert nonunit > 0 and error < 1e-9 and du < 1e-12
    surface = vtkDataSetSurfaceFilter()
    surface.SetInputData(out)
    surface.SetNonlinearSubdivisionLevel(2)
    surface.Update()
    assert surface.GetOutput().GetNumberOfPoints() > 0
    return report


if __name__ == "__main__":
    data = [write(name) for name in sys.argv[1:]]
    Path("readback.json").write_text(json.dumps(data, indent=2))
