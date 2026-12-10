"""Write the witness displacement at vertices and physical stresses at subcell centers."""

import argparse
import json
from itertools import product
from pathlib import Path
import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk
from solve_fillet import make_cells, maps, tensor


def points(x):
    return np.array(list(product(x, repeat=3)))


def array(values, name):
    a = numpy_to_vtk(np.ascontiguousarray(values), deep=True)
    a.SetName(name)
    return a


def export(feature, job, fields, output, n):
    body = json.loads(feature.read_bytes())["body"]
    mat = json.loads(job.read_bytes())["material"]
    e, nu = mat["young_mpa"], mat["poisson"]
    mu = e / (2 * (1 + nu))
    lam = e * nu / ((1 + nu) * (1 - 2 * nu))
    data = np.load(fields)
    u = data["u_mm"].reshape(-1, 3)
    grid = vtk.vtkUnstructuredGrid()
    vertices = points(np.linspace(0, 1, n + 1))
    centers = points((np.arange(n) + 0.5) / n)
    basis, _ = tensor([2] * 3, vertices)
    _, deriv = tensor([2] * 3, centers)
    positions = []
    disp = []
    stresses = []
    von_mises = []
    offsets = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [1, 1, 1],
            [0, 1, 1],
        ]
    )
    for ordinal, cell in enumerate(make_cells(body)):
        coefficients = u[data[cell.id].ravel()]
        xyz, _ = maps(cell, vertices)
        _, jac = maps(cell, centers)
        grad = coefficients.T @ (np.stack(deriv, axis=2) @ np.linalg.inv(jac))
        strain = (grad + grad.transpose(0, 2, 1)) / 2
        sig = 2 * mu * strain + lam * np.trace(strain, axis1=1, axis2=2)[
            :, None, None
        ] * np.eye(3)
        dev = sig - np.trace(sig, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        stresses.extend(sig.reshape(-1, 9))
        von_mises.extend(np.sqrt(1.5 * np.sum(dev * dev, axis=(1, 2))))
        positions.extend(xyz)
        disp.extend(basis @ coefficients)
        for corner in product(range(n), repeat=3):
            ids = np.ravel_multi_index(
                (offsets + corner).T, (n + 1,) * 3
            ) + ordinal * len(vertices)
            grid.InsertNextCell(vtk.VTK_HEXAHEDRON, len(ids), ids)
    pts = vtk.vtkPoints()
    pts.SetData(array(positions, "position_mm"))
    grid.SetPoints(pts)
    grid.GetPointData().SetVectors(array(disp, "displacement_mm"))
    grid.GetCellData().SetTensors(array(stresses, "stress_mpa"))
    grid.GetCellData().SetScalars(array(von_mises, "von_mises_mpa"))
    writer = vtk.vtkXMLUnstructuredGridWriter()
    writer.SetFileName(str(output))
    writer.SetInputData(grid)
    writer.SetDataModeToBinary()
    if writer.Write() != 1:
        raise IOError(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("feature", "job", "fields", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    export(**vars(args), n=6)
