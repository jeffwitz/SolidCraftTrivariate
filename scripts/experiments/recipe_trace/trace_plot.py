"""Map the rank witnesses, not a loaded field. Optional interactive VTK export."""

import argparse
import json
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from src.exact.modular import independent


def load(folder, key):
    info = []
    ranks = []
    for p in (1000003, 1000033):
        data = json.loads((folder / f"{key}-{p}.json").read_text())
        if (
            data.pop("prime") != p
            or not independent(np.array(data.pop("minor")), p).all()
        ):
            raise ValueError("bad quadratic witness")
        ranks.append(np.load(folder / f"{key}-{p}-faces.npz")["ranks"])
        info.append(data)
    if info[0] != info[1] or not np.array_equal(*ranks):
        raise ValueError("different images; report separately")
    v = json.loads((folder / f"{key}-readback.json").read_text())
    r = ranks[0]
    b = info[0]["bounds"]
    c = np.load(folder / f"{key}-readback.npz")
    if not v["success"] or not (
        len(c["centers"]) == len(r) == info[0]["base"]["faces"]
    ):
        raise ValueError("different domains")
    for i, name in enumerate(("coarse", "fine")):
        t = b[name]
        if (
            t["rows"] != r[:, i].sum()
            or t["columns"] - t["rank"] != t["dimension_at_most"]
        ):
            raise ValueError("rank accounting")
    return b, r, c["centers"], c["diagnostics"], v["axial"]


def export_vtk(dst, key, ranks, peaks):
    """One cell-data record per small facet at the Q2 trace nodes."""
    import vtk
    from vtk.util.numpy_support import (
        numpy_to_vtk,
        numpy_to_vtkIdTypeArray,
        vtk_to_numpy,
    )
    from domain import Mesh
    from physical import group
    from clocks import trace_nodes
    from maps import geometry
    from domain import reference

    m = Mesh.load(key)
    if len(ranks) != len(m.internal):
        raise ValueError("incidence")
    x = np.zeros((m.n, 3))
    ids = []
    zones = []
    types = []
    owners = []
    for c in m.cells:
        x[c.ids] = geometry(c.net.astype(float), reference(c.prism)[2])[0]
    for pair in m.internal:
        (c, _, poly), (d, _, _) = pair
        nodes = trace_nodes(c, poly)
        if len(poly) == 3:
            # triangular lattice: (00,01,02,10,11,20)
            pieces = [[0, 3, 1], [1, 3, 4], [1, 4, 2], [3, 5, 4]]
        else:
            pieces = [[i, i + 3, i + 4, i + 1] for i in [0, 1, 3, 4]]
        ids.append(nodes[np.asarray(pieces)].ravel())
        owners.append([c.index, d.index])
        zones.append(["retained", "mantle", "plug"].index(group(pair).split("-")[0]))
        types.append(int(c.prism) + int(d.prism))
    vtkpoints = vtk.vtkPoints()
    vtkpoints.SetData(numpy_to_vtk(x, deep=1))
    cells = vtk.vtkCellArray()
    off = np.r_[0, np.repeat([len(t) // 4 for t in ids], 4).cumsum()]
    cells.SetData(
        numpy_to_vtkIdTypeArray(off, deep=1),
        numpy_to_vtkIdTypeArray(np.concatenate(ids), deep=1),
    )
    surface = vtk.vtkPolyData()
    surface.SetPoints(vtkpoints)
    surface.SetPolys(cells)
    values = dict(
        face=np.arange(len(ids)),
        owners=owners,
        zone=zones,
        wedges=types,
        rank_nodes=ranks[:, 0],
        rank_quarter=ranks[:, 1],
        extra=ranks[:, 1] - ranks[:, 0],
        max_normal_column=peaks[:, 0],
    )
    for name, v in values.items():
        a = numpy_to_vtk(np.repeat(v, 4, axis=0), deep=1)
        a.SetName(name)
        surface.GetCellData().AddArray(a)
    surface.GetCellData().SetActiveScalars("extra")
    out = dst / f"{key}-physical-traces.vtp"
    w = vtk.vtkXMLPolyDataWriter()
    # Appended base64 fails to round-trip with the local VTK XML reader.
    w.SetDataModeToBinary()
    w.SetFileName(str(out))
    w.SetInputData(surface)
    if w.Write() != 1:
        raise IOError("VTK output")
    t = vtk.vtkXMLPolyDataReader()
    t.SetFileName(str(out))
    t.Update()
    if t.GetOutput().GetNumberOfCells() != 4 * len(ids):
        raise ValueError("VTK readback")
    for name, v in values.items():
        saved = vtk_to_numpy(t.GetOutput().GetCellData().GetArray(name))
        if not np.array_equal(saved, np.repeat(v, 4, axis=0)):
            raise ValueError(("VTK field mismatch", name))


def render(folder, dst):
    ink = "#123950"
    muted = "#436377"
    teal = "#007869"
    red = "#b34128"
    colors = ["#8aaabd", "#168882", "#dc8320", "#b12b43"]
    plt.rcParams.update({"text.color": ink, "font.size": 10, "axes.labelcolor": ink})
    fig = plt.figure(figsize=(13, 8.2))
    fig.text(
        0.028,
        0.944,
        "C5    /    Which gradient jumps do the trace nodes miss?",
        size=19,
        weight="bold",
    )
    fig.text(
        0.028,
        0.901,
        "Scalar L0 field with affine correction    •    One mark per interface    •    Rank of the physical normal-derivative jump, not stress",
        color=muted,
        size=11,
    )
    for i, (label, color) in enumerate(
        zip(["No extra rank witnessed", "+1 to 4", "+5 to 8", "+9 or more"], colors)
    ):
        x = [0.028, 0.304, 0.477, 0.65][i]
        fig.text(x, 0.846, "●", size=14, color=color)
        fig.text(x + 0.023, 0.848, label, size=10, weight="bold")
    for i, (key, title) in enumerate([("H", "All hexes"), ("A", "16 floor prisms")]):
        bounds, r, x, peaks, axial = load(folder, key)
        if dst:
            export_vtk(dst, key, r, peaks)
        gain = np.diff(r, axis=1).ravel()
        classes = np.digitize(gain, [1, 5, 9])
        left = 0.028 + 0.49 * i
        fig.text(left, 0.785, key + "    " + title, weight="bold", size=14)
        n = int(np.sum(gain > 0))
        fig.text(
            left,
            0.748,
            f"{n:,} of {len(r):,} faces reveal more constraints between nodes ({n / len(r):.1%})",
            size=10,
        )
        ax = fig.add_axes([left - 0.006, 0.292, 0.443, 0.45])
        # Orthographic projection. Draw high-rank witnesses last, not a
        # hidden-surface render (these are interior interfaces).
        a, b = np.radians([31, 25])
        first = np.array([np.cos(a), np.sin(a), 0])
        up = np.array([-np.sin(a) * np.sin(b), np.cos(a) * np.sin(b), np.cos(b)])
        x = x @ np.stack([first, up], axis=1)
        for k, col in enumerate(colors):
            q = x[classes == k]
            ax.scatter(
                *q.T,
                c=col,
                s=[1.6, 3, 4, 10][k],
                alpha=[0.18, 0.56, 0.63, 0.95][k],
                edgecolors="none",
                zorder=k,
            )
        ax.set_axis_off()
        ax.set_aspect("equal")
        ax.margins(0.025)
        fig.text(left, 0.247, "Whole body   /   at most", color=muted, weight="bold")
        fig.text(
            left + 0.234,
            0.247,
            "Local plug   /   exterior fixed",
            color=muted,
            weight="bold",
        )
        for j, (label, tag) in enumerate(
            [
                ("C⁰ start", "fine"),
                ("C¹ at nodes", "coarse"),
                ("C¹ on finer grid", "fine"),
            ]
        ):
            row = bounds[tag]
            v = row["dimension_at_most"] if j else row["columns"]
            y = 0.197 - 0.045 * j
            fig.text(left, y, label)
            fig.text(
                left + 0.183,
                y,
                f"{v:,}",
                ha="right",
                weight="bold",
                color=red if j == 2 else ink,
            )
        plug = bounds["plug_internal"]
        for j, (label, v, col) in enumerate(
            [
                ("C⁰ nodal slots", plug["columns"], ink),
                ("C¹ on all internal faces", plug["dimension_at_most"], red),
                ("C¹ axial modes built", axial["modes"], teal),
            ]
        ):
            y = 0.197 - 0.045 * j
            fig.text(left + 0.234, y, label)
            fig.text(left + 0.443, y, f"{v:,}", ha="right", weight="bold", color=col)
    fig.text(
        0.028,
        0.038,
        "Scalar counts before essential conditions. Axial modes keep lateral joins C⁰. Finite tests bound the full C¹ dimension from above.",
        size=10,
        color=muted,
    )
    fig.savefig(folder / "traces.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--vtk", type=Path)
    args = parser.parse_args()
    render(args.folder, args.vtk)
