"""Visual readout only. Per-chart samples; no averaging or mesh for solving."""

import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
from full_jet_field import Field, af
from readback import von_mises


def export(output="crossing-q14.vtu", subdivisions=5):
    m = Field()
    sample = m.sampler(np.load("u14.npy"))
    axis = np.linspace(0, 1, subdivisions + 1)
    t = af.grid(axis, axis, axis)
    index = np.arange(len(t)).reshape((len(axis),) * 3)
    ids = np.column_stack(
        [
            index[
                a : a + subdivisions, b : b + subdivisions, c : c + subdivisions
            ].ravel()
            for c in (0, 1)
            for a, b in [(0, 0), (1, 0), (1, 1), (0, 1)]
        ]
    )
    index = np.vstack([ids + len(t) * i for i in range(len(m.cells))])
    cells = vtk.vtkCellArray()
    cells.SetData(8, numpy_to_vtkIdTypeArray(index.ravel(), deep=True))
    grid = vtk.vtkUnstructuredGrid()
    grid.SetCells(vtk.VTK_HEXAHEDRON, cells)
    values = [sample(c, t, m.job["material"])[:3] for c in m.cells]
    xyz, u, s = map(np.vstack, zip(*values))
    nodes = vtk.vtkPoints()
    nodes.SetData(numpy_to_vtk(xyz, deep=True))
    grid.SetPoints(nodes)
    for name, v in [
        ("von_Mises_MPa", von_mises(s)),
        ("displacement_mm", u),
        ("stress_MPa", s.reshape(-1, 9)),
    ]:
        if not np.isfinite(v).all():
            raise ValueError(name)
        array = numpy_to_vtk(v, deep=True)
        array.SetName(name)
        grid.GetPointData().AddArray(array)
    for name, v in [
        ("native_cell", np.arange(len(m.cells))),
        ("polynomial_region", m.labels),
    ]:
        array = numpy_to_vtk(np.repeat(v, len(ids)), deep=True)
        array.SetName(name)
        grid.GetCellData().AddArray(array)
    grid.GetPointData().SetActiveScalars("von_Mises_MPa")
    grid.GetPointData().SetActiveVectors("displacement_mm")
    writer = vtk.vtkXMLUnstructuredGridWriter()
    writer.SetDataModeToBinary()
    writer.SetInputData(grid)
    writer.SetFileName(output)
    if writer.Write() != 1:
        raise IOError(output)
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(output)
    reader.Update()
    out = reader.GetOutput()
    if out.GetNumberOfCells() != len(index) or out.GetNumberOfPoints() != len(xyz):
        raise ValueError("incomplete VTU")
    print("VTU visualization only", out.GetNumberOfCells(), out.GetNumberOfPoints())


if __name__ == "__main__":
    export()
