"""Translate the mixed_sweep diagnostic CSV to high-order VTK Bézier volumes.

Each cell keeps its own control indices. The exact, possibly partial coupling
is in the Rust extraction. This floating-point file is a visualization only.
"""

import argparse
import csv
from fractions import Fraction
from itertools import groupby
from math import comb
from pathlib import Path

import numpy as np
import vtk


def cells(source):
    with open(source, newline="", encoding="utf-8") as f:
        for i, group in groupby(csv.DictReader(f), key=lambda r: int(r["cell"])):
            rows = list(group)
            kind = rows[0]["kind"]
            size = {"hex": 16, "cap": 48, "left": 20, "right": 20}.get(kind)
            if (
                size is None
                or [int(r["row"]) for r in rows] != list(range(size))
                or any(r["kind"] != kind for r in rows)
            ):
                raise ValueError(f"Bad control net for cell {i}")
            yield (
                i,
                kind,
                np.array(
                    [
                        [float(Fraction(r[k])) for k in ("x", "y", "z", "weight")]
                        for r in rows
                    ]
                ),
            )


def layout(kind):
    if kind in ("left", "right"):
        cell = vtk.vtkBezierWedge()
        cell.SetOrder(3, 3, 1, 20)
        indices = [
            (i - j, j, k) for i in range(4) for j in range(i + 1) for k in range(2)
        ]
        degrees = (3, 3, 1)
    else:
        cell = vtk.vtkBezierHexahedron()
        degrees = (3, 3, 2) if kind == "cap" else (3, 1, 1)
        cell.SetOrder(*degrees)
        indices = [
            (i, j, k)
            for i in range(4)
            for j in range(degrees[1] + 1)
            for k in range(degrees[2] + 1)
        ]
    order = [cell.PointIndexFromIJK(*ijk) for ijk in indices]
    if sorted(order) != list(range(len(indices))):
        raise ValueError("Invalid VTK Bernstein permutation")
    return cell.GetCellType(), degrees, order


def export(source, output):
    data = vtk.vtkUnstructuredGrid()
    points = vtk.vtkPoints()
    points.SetDataTypeToDouble()
    data.SetPoints(points)
    deg = vtk.vtkIntArray()
    deg.SetName("HigherOrderDegrees")
    deg.SetNumberOfComponents(3)
    weights = vtk.vtkDoubleArray()
    weights.SetName("RationalWeights")
    kind_id = vtk.vtkIntArray()
    kind_id.SetName("CellFamily")
    for i, kind, net in cells(source):
        if i != data.GetNumberOfCells():
            raise ValueError("Missing or repeated cell")
        tag, degrees, order = layout(kind)
        ids = vtk.vtkIdList()
        ids.SetNumberOfIds(len(net))
        for index, (x, y, z, w) in zip(order, net):
            ids.SetId(index, points.InsertNextPoint(x, y, z))
            weights.InsertNextValue(w)
        data.InsertNextCell(tag, ids)
        deg.InsertNextTuple3(*degrees)
        kind_id.InsertNextValue({"hex": 0, "left": 1, "right": 1, "cap": 2}[kind])
    data.GetPointData().SetRationalWeights(weights)
    data.GetCellData().SetHigherOrderDegrees(deg)
    data.GetCellData().SetScalars(kind_id)
    writer = vtk.vtkXMLUnstructuredGridWriter()
    writer.SetFileName(str(output))
    writer.SetInputData(data)
    writer.SetDataModeToBinary()
    if not data.GetNumberOfCells() or not writer.Write():
        raise ValueError("Expected a nonempty volume file")
    check(source, output)


def check(source, output):
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(output))
    reader.Update()
    grid = reader.GetOutput()
    for i, kind, net in cells(source):
        cell = grid.GetCell(i)
        if cell.GetNumberOfPoints() != len(net):
            raise ValueError(f"Wrong order for cell {i}")
        for u, v, w in [(0.23, 0.39, 0.42), (0.72, 0.11, 0.94)]:
            # Independent Bernstein formula in the kernel order.
            if kind in ("hex", "cap"):

                def basis(t, p):
                    return [
                        comb(p, k) * t**k * (1 - t) ** (p - k) for k in range(p + 1)
                    ]

                b = np.kron(
                    np.kron(basis(u, 3), basis(v, 3 if kind == "cap" else 1)),
                    basis(w, 2 if kind == "cap" else 1),
                )
            else:
                b = [
                    comb(3, k)
                    * comb(k, j)
                    * u ** (k - j)
                    * v**j
                    * (1 - u - v) ** (3 - k)
                    for k in range(4)
                    for j in range(k + 1)
                ]
                b = np.kron(b, [1 - w, w])
            expected = np.average(net[:, :3], axis=0, weights=b * net[:, 3])
            xyz = [0.0] * 3
            cell.EvaluateLocation(vtk.reference(0), (u, v, w), xyz, [0.0] * len(net))
            np.testing.assert_allclose(
                xyz, expected, rtol=1e-12, atol=1e-11, err_msg=f"cell {i}"
            )


def bernstein(kind, u, v, w):
    def bern(t, p):
        return np.array([comb(p, j) * t**j * (1 - t) ** (p - j) for j in range(p + 1)])

    if kind in ("left", "right"):
        b = np.array(
            [
                comb(3, i) * comb(i, j) * (1 - u - v) ** (3 - i) * u ** (i - j) * v**j
                for i in range(4)
                for j in range(i + 1)
            ]
        )
    else:
        b = (bern(u, 3)[:, None] * bern(v, 3 if kind == "cap" else 1)[None, :]).reshape(
            -1, u.size
        )
    b = (b[:, None] * bern(w, 2 if kind == "cap" else 1)[None, :]).reshape(-1, u.size)
    return b.T


def jacobians(kind, net, p):
    b = bernstein(kind, *p)
    # Differentiate the independent basis with a complex increment.
    q = b @ net
    jac = []
    for k in range(3):
        t = p.astype(complex)
        t[k] += 1e-20j
        d = bernstein(kind, *t).imag / 1e-20 @ net
        jac.append(
            (d[:, :, :3] - d[:, :, 3:] * q[:, :, :3] / q[:, :, 3:]) / q[:, :, 3:]
        )
    return np.linalg.det(np.stack(jac, axis=-1))


def volume(groups, order):
    t, w = np.polynomial.legendre.leggauss(order)
    p = np.array(np.meshgrid(*[(1 + t) / 2] * 3)).reshape(3, -1)
    weights = np.prod(np.meshgrid(*[w / 2] * 3), axis=0).ravel()
    total = 0.0
    for kind, net in groups.items():
        prism = kind in ("left", "right")
        if prism:
            s, v, z = p
            pts = np.array([s * (1 - v), s * v, z])
        else:
            pts = p
        det = jacobians(kind, net, pts)
        if not np.all(np.isfinite(det)) or det.min() <= 0:
            raise ValueError(f"{kind} invalid sampled determinant {det.min()}")
        total += np.sum(det @ (weights * p[0] if prism else weights))
        if prism:
            # Three vertices of each triangular end. No collapsed apex.
            xyz = np.array([[0, 1, 0] * 2, [0, 0, 1] * 2, [0, 0, 0, 1, 1, 1]], float)
            d = jacobians(kind, net, xyz)
            if np.min(d) <= 0:
                raise ValueError("Nonpositive prism determinant at vertex")
            if order == 14:
                print(kind, "minimum vertex determinant", d.min())
    print("order", order, "volume", total)
    return total


def integrate(path):
    groups = {}
    for _, kind, net in cells(path):
        net[:, :3] *= net[:, 3:]
        groups.setdefault(kind, []).append(net)
    groups = {k: np.stack(v) for k, v in groups.items()}
    for n in (6, 10, 14):
        volume(groups, n)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--integrate",
        action="store_true",
        help="Reintegrate the exported nets independently in binary64",
    )
    args = parser.parse_args()
    if (
        args.source.resolve() == args.output.resolve()
        or args.output.exists()
        and args.output.samefile(args.source)
    ):
        parser.error("Choose a VTU destination distinct from the CSV")
    export(args.source, args.output)
    if args.integrate:
        integrate(args.source)
