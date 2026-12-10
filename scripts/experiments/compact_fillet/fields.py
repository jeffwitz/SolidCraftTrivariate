"""Write corner-safe ParaView output: nodal u and cell-center tensor stresses."""

import argparse
import json
from itertools import product
from pathlib import Path
import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk
from solve_fillet import make_cells, maps, tensor


def write(feature, jobfile, fields, output, n):
    cells = make_cells(json.loads(feature.read_bytes())["body"])
    data = np.load(fields)
    mat = json.loads(jobfile.read_bytes())["material"]
    E, nu = mat["young_mpa"], mat["poisson"]
    G = E / (2 * (1 + nu))
    lam = G * 2 * nu / (1 - 2 * nu)
    grid = vtk.vtkUnstructuredGrid()
    points = vtk.vtkPoints()
    points.SetDataTypeToDouble()
    grid.SetPoints(points)
    x = np.linspace(0, 1, n + 1)
    coords = np.array(list(product(x, repeat=3)))
    centers = np.array(list(product((x[:-1] + x[1:]) / 2, repeat=3)))
    N, _ = tensor([2] * 3, coords)
    _, dN = tensor([2] * 3, centers)
    U = []
    stress = []
    von = []
    strain = []
    for c in cells:
        coeff = data["u_mm"].reshape(-1, 3)[data[c.id].ravel()]
        xyz, _ = maps(c, coords)
        u = N @ coeff
        _, J = maps(c, centers)
        grad = np.stack([d @ coeff for d in dN], axis=2) @ np.linalg.inv(J)
        e = 0.5 * (grad + grad.swapaxes(1, 2))
        s = 2 * G * e + lam * np.trace(e, axis1=1, axis2=2)[:, None, None] * np.eye(3)
        dev = s - np.trace(s, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        stress.extend(s.reshape(-1, 9))
        strain.extend(e.reshape(-1, 9))
        von.extend(np.sqrt(1.5 * np.sum(dev**2, axis=(1, 2))))
        start = points.GetNumberOfPoints()
        for v in xyz:
            points.InsertNextPoint(*v)
        U.extend(u)
        for i, j, k in product(range(n), repeat=3):
            ids = vtk.vtkIdList()
            for a, b, d in [
                (0, 0, 0),
                (1, 0, 0),
                (1, 1, 0),
                (0, 1, 0),
                (0, 0, 1),
                (1, 0, 1),
                (1, 1, 1),
                (0, 1, 1),
            ]:
                ids.InsertNextId(
                    start + (i + a) * (n + 1) ** 2 + (j + b) * (n + 1) + k + d
                )
            grid.InsertNextCell(vtk.VTK_HEXAHEDRON, ids)
    for target, name, values in [
        (grid.GetPointData(), "displacement_mm", U),
        (grid.GetCellData(), "stress_mpa", stress),
        (grid.GetCellData(), "strain", strain),
        (grid.GetCellData(), "von_mises_mpa", von),
    ]:
        arr = numpy_to_vtk(np.asarray(values), deep=True)
        arr.SetName(name)
        target.AddArray(arr)
    out = vtk.vtkXMLUnstructuredGridWriter()
    out.SetFileName(str(output))
    out.SetInputData(grid)
    out.SetDataModeToBinary()
    if out.Write() != 1:
        raise IOError("failed to write ParaView output")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("feature", "job", "fields", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--subdivisions", type=int, default=5)
    a = p.parse_args()
    write(a.feature, a.job, a.fields, a.output, a.subdivisions)
