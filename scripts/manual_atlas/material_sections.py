"""Plot two physical sections from a solved Q2 C1 VTU. No GUI or nodal recovery."""

import argparse
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy


def section(volume, axis, distance):
    plane = vtk.vtkPlane()
    plane.SetNormal(*np.eye(3)[axis])
    plane.SetOrigin(*(np.eye(3)[axis] * distance))
    cutter = vtk.vtkCutter()
    cutter.SetInputData(volume)
    cutter.SetCutFunction(plane)
    cutter.GenerateTrianglesOn()
    cutter.Update()
    cut = cutter.GetOutput()
    coord = vtk_to_numpy(cut.GetPoints().GetData())
    scalars = vtk_to_numpy(cut.GetPointData().GetArray("point_von_mises_mpa"))
    triangles = vtk_to_numpy(cut.GetPolys().GetConnectivityArray()).reshape(-1, 3)
    return coord[:, 1 - axis], coord[:, 2], triangles, scalars


def render(vtu, output):
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(vtu))
    reader.Update()
    mesh = reader.GetOutput()
    maxima = vtk_to_numpy(mesh.GetPointData().GetArray("point_von_mises_mpa"))
    peak = vtk_to_numpy(mesh.GetPoints().GetData())[maxima.argmax()]
    ink = "#173b37"
    green = "#17745e"
    paper = "#fffefa"
    cmap = mpl.colors.LinearSegmentedColormap.from_list(
        "stress", ["#dff4e8", "#60bba2", "#187962", "#143f47", "#ba4d23", "#ee9935"]
    )
    plt.rcParams.update(
        {
            "text.color": ink,
            "axes.labelcolor": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "axes.edgecolor": "#afcec2",
            "axes.facecolor": paper,
        }
    )
    fig = plt.figure(figsize=(11, 5.2), facecolor=paper)
    fig.text(
        0.028, 0.925, "Von Mises stress on two material sections", weight=700, size=17
    )
    fig.add_artist(plt.Line2D([0.028, 0.975], [0.885, 0.885], lw=1, color="#afcec2"))
    for axis, pos in [
        (1, [0.068, 0.185, 0.468, 0.56]),
        (0, [0.615, 0.185, 0.28, 0.56]),
    ]:
        distance = peak[axis]
        x, y, indices, values = section(mesh, axis, distance)
        ax = fig.add_axes(pos)
        image = ax.tripcolor(
            x,
            y,
            indices,
            values,
            shading="gouraud",
            cmap=cmap,
            norm=mpl.colors.Normalize(0, 7.5),
        )
        ax.set_aspect("equal")
        ax.set_title(
            f"{'xy'[axis]} = {distance:.3f} mm", weight=700, color=green, pad=13
        )
        ax.set_xlabel("yx"[axis] + "  (mm)")
        ax.set_ylabel("z  (mm)")
        ax.set_ylim(0, 50)
        ax.set_xlim(mesh.GetBounds()[2 * (1 - axis) : 2 * (2 - axis)])
        ax.plot(peak[1 - axis], peak[2], "o", ms=10, mec=ink, mfc="none", mew=1.5)
        print(len(indices), "triangles", values.min(), values.max())
    bar = fig.colorbar(image, cax=fig.add_axes([0.928, 0.185, 0.018, 0.56]))
    bar.ax.set_title("MPa", fontsize=11, pad=12)
    fig.text(
        0.5,
        0.033,
        "Circles mark the largest exported point value. Both cuts use the undeformed coordinates.",
        ha="center",
        size=11,
    )
    fig.savefig(output, dpi=185)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vtu", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    render(args.vtu, args.output)
