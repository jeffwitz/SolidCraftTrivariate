"""Diagnostic after the frozen comparison. Show actual leaf pitches at P5 peaks."""

import gzip
import json
from pathlib import Path
import sys

import numpy as np
from plot_mixed_fem import RAMP, plt, INK, GREEN, ORANGE, PAPER
from matplotlib.collections import LineCollection
from mixed_physical import grids, mech, read

from compare_mixed_fem import ROOT


def cells(grid, points):
    f, _, lay = grid
    depth, row, t = mech.locate_leaf(f, lay, points)
    _, keep = np.unique(np.column_stack((depth, row)), axis=0, return_index=True)
    if "scales" in lay:
        step = f["h"] / lay["scales"][depth]
    else:
        step = f["h"] / 2 ** np.column_stack((depth * 0, depth, depth))
    a = points - t * step @ f["axes"].T
    b = a + step @ f["axes"].T
    return np.stack((a[keep], b[keep]), axis=1), depth, abs(b - a)


def draw(fem, out):
    with (out / "sections.txt").open() as fp:
        model = read(fp)
    with gzip.open(ROOT / "docs/results/physical-thb/result.json.gz", "rt") as fp:
        published = mech.layout(json.load(fp))
    r = json.loads((out / "metrics.json").read_text())
    peak = np.array(
        [p["reference_mm"] for p in r["fields"]["published"]["profiles"][::2]]
    )
    data = np.load(fem / "P5-cut0.npz")
    x, z = np.meshgrid(data["x"], data["z"])
    y = np.full_like(x, data["y"])
    xyz = np.column_stack([x.ravel(), y.ravel(), z.ravel()])
    mask = np.isfinite(data["f"])
    fig, axes = plt.subplots(
        2, 2, figsize=(14, 7.5), gridspec_kw={"width_ratios": [2.3, 1]}
    )
    fig.subplots_adjust(
        left=0.055, right=0.985, top=0.817, bottom=0.092, wspace=0.10, hspace=0.28
    )
    fig.text(0.046, 0.935, "Where do the extra knots go?", fontsize=21, weight="bold")
    fig.text(
        0.046,
        0.88,
        "Y = −19.4705 mm    /    The orange ring marks the FEM profile maximum 0.5 mm inside the wall. White is void.",
        color=GREEN,
        fontsize=12,
    )
    for i, (label, grid) in enumerate(
        [
            (
                "Mixed atlas   /   Immersed THB, central band (n = 15)",
                grids(model, 15, True),
            ),
            ("Earlier atlas   /   Immersed THB, depth 5", published),
        ]
    ):
        rect, _, _ = cells(grid, xyz)
        _, levels, h = cells(grid, peak)
        print(label, "levels", levels, "X and Z pitch", h[:, [0, 2]])
        ax, zoom = axes[i]
        boxes = [
            [(a, b), (c, b), (c, d), (a, d), (a, b)] for (a, _, b), (c, _, d) in rect
        ]
        for j, panel in enumerate([ax, zoom]):
            panel.set_aspect("equal")
            panel.contourf(
                x, z, mask.astype(float), levels=[0.5, 1.5], colors=["#d9eee6"]
            )
            panel.add_collection(
                LineCollection(
                    boxes,
                    colors="#227962",
                    lw=0.43 if j else 0.29,
                    alpha=0.72,
                    zorder=1,
                )
            )
            panel.contourf(x, z, mask.astype(float), levels=[-0.5, 0.5], colors=[PAPER])
            panel.contour(
                x, z, mask.astype(float), levels=[0.5], colors=[INK], linewidths=1.4
            )
            panel.plot(
                peak[0, 0],
                peak[0, 2],
                "o",
                ms=10 if j else 7,
                mfc="none",
                mec=ORANGE,
                mew=2.2,
            )
            if i:
                panel.set_xlabel("X (mm)")
        ax.set_xlim(x.min(), x.max())
        ax.set_ylim(z.min(), z.max())
        ax.set_title(label, loc="left", weight="bold", fontsize=13)
        ax.set_ylabel("Z (mm)")
        zoom.set_xlim(29, 35)
        zoom.set_ylim(29, 34)
        zoom.set_title(
            f"Tip cell   ·   {h[0, 0]:.2f} × {h[0, 2]:.2f} mm",
            color=GREEN,
            fontsize=12,
            weight="bold",
        )
    fig.savefig(out / "resolution.png", dpi=154)
    plt.close(fig)


def compare(fem, out):
    r = json.loads((out / "metrics.json").read_text())
    fig, axes = plt.subplots(2, 4, figsize=(16, 5.2))
    fig.subplots_adjust(
        left=0.058, right=0.988, bottom=0.15, top=0.72, wspace=0.065, hspace=0.22
    )
    fig.text(
        0.04,
        0.90,
        "Two sections   /   von Mises stress (MPa)",
        weight="bold",
        fontsize=19,
    )
    for i in [0, 1]:
        data = np.load(fem / f"P5-cut{i}.npz")
        x, z = data["x"], data["z"]
        for j, (key, label) in enumerate(
            [
                ("fem", "Reference mesh"),
                ("published", "Earlier atlas"),
                ("thb15-shared", "Mixed atlas"),
                ("thb15-split", "Mixed atlas"),
            ]
        ):
            if key == "fem":
                m = data["f"]
                dofs = r["reference"]["levels"]["P5"]["free"]
            else:
                m = np.load(out / (key + ".npz"))["maps"][i]
                dofs = r["fields"][key]["free_dofs"]
            a, b = np.unravel_index(np.nanargmax(m), m.shape)
            ax = axes[i, j]
            im = ax.imshow(
                m,
                origin="lower",
                extent=[x[0] - 0.025, x[-1] + 0.025, z[0] - 0.025, z[-1] + 0.025],
                vmin=0,
                vmax=16,
                cmap=RAMP,
                interpolation="nearest",
            )
            for c, w in [("white", 3), (INK, 1.4)]:
                ax.plot(x[b], z[a], "+", ms=11, mew=w, color=c)
            ax.text(
                0.955,
                0.055,
                f"{m[a, b]:.2f} MPa",
                ha="right",
                weight="bold",
                transform=ax.transAxes,
                bbox=dict(edgecolor="none", facecolor=PAPER, pad=2),
            )
            if i == 0:
                field = {
                    "fem": "FEM, P2 with local P3",
                    "published": "Immersed THB, depth 5",
                    "thb15-shared": "Immersed THB 15, shared",
                    "thb15-split": "Immersed THB 15, split",
                }[key]
                ax.text(
                    0,
                    1.24,
                    label,
                    transform=ax.transAxes,
                    fontsize=12,
                    weight="bold",
                    color=GREEN,
                )
                ax.set_title(field, loc="left", weight="bold", fontsize=10)
                ax.set_title(f"{dofs:,} DOFs", loc="right", fontsize=10, color=GREEN)
                ax.set_xticks([])
            else:
                ax.set_xlabel("X (mm)")
            if j:
                ax.set_yticks([])
            else:
                ax.set_ylabel(f"Y = {float(data['y']):g} mm\nZ (mm)")
    fig.colorbar(
        im,
        cax=fig.add_axes([0.654, 0.918, 0.33, 0.024]),
        orientation="horizontal",
        ticks=np.arange(0, 17, 2),
    )
    fig.savefig(out / "fine.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    fem, out = map(Path, sys.argv[1:])
    draw(fem, out)
    compare(fem, out)
