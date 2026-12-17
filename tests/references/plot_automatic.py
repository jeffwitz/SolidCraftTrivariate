"""Show transverse levels, direct stresses on common sections."""

from pathlib import Path
import gzip
import json
import sys

import numpy as np
from plot_mixed_fem import INK, GREEN, PAPER, RAMP, plt
from matplotlib.colors import ListedColormap
from matplotlib.collections import LineCollection
from compare_mixed_fem import RESULTS
from plot_mixed_resolution import cells
from physical_thb import layout

LABELS = {
    "earlier16": "Earlier atlas",
    "curvature": "Curvature",
    "pilot": "One pilot",
    "wider": "Curvature · 80k",
    "graded": "Graded",
    "gradedWide": "Graded · 80k",
}
PALETTE = ["#ded2ba", "#d1e6db", "#97d3c4", "#42aa92", "#146475", "#e98036", "#882947"]


def load(out, name):
    if name == "earlier16":
        p = RESULTS / "physical-thb/result.json.gz"
    else:
        p = out / (name + ".json.gz")
    with gzip.open(p, "rt") as fp:
        return layout(json.load(fp))


def hierarchy(fem, out, names, rows):
    data = np.load(fem / "P5-cut0.npz")
    x, z = np.meshgrid(data["x"], data["z"])
    xyz = np.column_stack([x.ravel(), np.full(x.size, data["y"]), z.ravel()])
    mask = np.isfinite(np.load(out / "curvature.npz")["maps"][0])
    fig, axes = plt.subplots(
        len(names),
        2,
        figsize=(13, 2.4 * len(names) + 1.85),
        gridspec_kw={"width_ratios": [2.45, 1]},
    )
    fig.subplots_adjust(
        left=0.06, right=0.954, top=0.878, bottom=0.092, hspace=0.38, wspace=0.04
    )
    fig.text(
        0.046,
        0.95,
        "Where does the grid spend its degrees of freedom?",
        weight="bold",
        size=19,
    )
    fig.text(
        0.046,
        0.916,
        "Transverse THB levels in the material   /   Y = −19.4705 mm   /   The right column enlarges the same tip.",
        size=12,
        color=GREEN,
    )
    for i, name in enumerate(names):
        g = load(out, name)
        boxes, lev, _ = cells(g, xyz)
        polys = [
            [(a, b), (c, b), (c, d), (a, d), (a, b)] for (a, _, b), (c, _, d) in boxes
        ]
        depth = np.where(mask, lev.reshape(x.shape), np.nan)
        for j, ax in enumerate(axes[i]):
            im = ax.imshow(
                depth,
                origin="lower",
                extent=[
                    x.min() - 0.025,
                    x.max() + 0.025,
                    z.min() - 0.025,
                    z.max() + 0.025,
                ],
                interpolation="nearest",
                cmap=ListedColormap(PALETTE),
                vmin=-0.5,
                vmax=6.5,
            )
            ax.add_collection(
                LineCollection(polys, color=INK, lw=0.4 if j else 0.2, alpha=0.55)
            )
            ax.contourf(
                x, z, mask.astype(float), levels=[-0.5, 0.5], colors=[PAPER], zorder=3
            )
            ax.contour(
                x,
                z,
                mask.astype(float),
                levels=[0.5],
                colors=[INK],
                linewidths=0.85,
                zorder=4,
            )
            if j:
                ax.set_xlim(29, 35)
                ax.set_ylim(28.6, 33.4)
                ax.set_title("Right tip", loc="left", weight="bold", size=10)
            else:
                ax.set_xlim(-15, 37)
                ax.set_ylim(21, 40)
                ax.set_title(LABELS[name], loc="left", weight="bold")
                ax.set_title(
                    f"{rows[name]['free_dofs']:,} free DOFs     ·     {rows[name]['calculation_s']:.2f} s",
                    loc="right",
                    color=GREEN,
                    size=10,
                )
                ax.set_ylabel("Z (mm)")
            ax.tick_params(length=2, labelsize=9)
            if i == len(names) - 1:
                ax.set_xlabel("X (mm)")
    fig.colorbar(
        im,
        cax=fig.add_axes([0.27, 0.03, 0.45, 0.012]),
        ticks=range(7),
        orientation="horizontal",
    )
    fig.text(0.25, 0.03, "Level", ha="right", weight="bold")
    fig.savefig(out / "auto-levels.png", dpi=136)
    plt.close(fig)


def stress(fem, out, names, rows):
    fig, axes = plt.subplots(len(names), 2, figsize=(13, 2.26 * len(names) + 2))
    fig.subplots_adjust(
        left=0.07, right=0.97, top=0.89, bottom=0.09, hspace=0.35, wspace=0.09
    )
    fig.text(
        0.047,
        0.954,
        "The same two sections after automatic refinement",
        weight="bold",
        size=19,
    )
    fig.text(
        0.047,
        0.922,
        "von Mises in MPa   /   Crosses mark the maximum of each raster. The profiles at 0.5 mm use different stations.",
        size=11,
        color=GREEN,
    )
    for i, name in enumerate(names):
        for j, ax in enumerate(axes[i]):
            d = np.load(fem / f"P5-cut{j}.npz")
            x, z = d["x"], d["z"]
            if name == "FEM":
                a = np.where(
                    np.isfinite(np.load(out / "curvature.npz")["maps"][j]),
                    d["f"],
                    np.nan,
                )
            else:
                a = np.load(out / (name + ".npz"))["maps"][j]
            im = ax.imshow(
                a,
                extent=[x[0] - 0.025, x[-1] + 0.025, z[0] - 0.025, z[-1] + 0.025],
                origin="lower",
                vmin=0,
                vmax=16,
                cmap=RAMP,
                interpolation="nearest",
            )
            r, c = np.unravel_index(np.nanargmax(a), a.shape)
            for color, width in (("white", 3.5), (INK, 1.4)):
                ax.plot(x[c], z[r], "+", ms=12, mew=width, c=color)
            ax.text(
                0.965,
                0.08,
                f"{a[r, c]:.3f} MPa",
                transform=ax.transAxes,
                ha="right",
                size=10,
                weight="bold",
            )
            plane = "B" if j else "A"
            ax.text(
                0.035,
                0.08,
                f"{plane}   /   Y = {float(d['y']):g} mm",
                transform=ax.transAxes,
                size=10,
            )
            if j == 0:
                ax.set_title(LABELS.get(name, name), loc="left", weight="bold")
                ax.set_ylabel("Z (mm)")
            else:
                ax.set_title(
                    f"{rows[name]['free_dofs']:,} free DOFs    ·    {rows[name]['calculation_s']:.2f} s",
                    loc="right",
                    color=GREEN,
                    size=10,
                )
            ax.tick_params(length=2, labelsize=9)
            if i == len(names) - 1:
                ax.set_xlabel("X (mm)")
    fig.colorbar(
        im,
        cax=fig.add_axes([0.27, 0.035, 0.45, 0.015]),
        ticks=range(0, 17, 2),
        orientation="horizontal",
    )
    fig.text(0.25, 0.035, "MPa", ha="right", weight="bold")
    fig.savefig(out / "auto-stress.png", dpi=142)
    plt.close(fig)


def profile_detail(fem, out):
    """Use cumulative station distances around the closed loop, centred on FEM."""
    from mixed_fem_tensor import von_mises
    from physical_thb import evaluator

    xyz = np.load(fem / "probes.npz")["xyz"][:, 0]
    ref = np.load(fem / "P5-probes.npy")[:, 0]
    material = json.loads((out / "job.json").read_text())["material"]
    with gzip.open(RESULTS / "physical-thb/result.json.gz", "rt") as fp:
        evaluate = evaluator(json.load(fp))
    old = von_mises(evaluate(xyz.reshape(-1, 3), material)[1]).reshape(ref.shape)
    models = [
        ("FEM", ref, INK, "-"),
        ("Earlier atlas", old, "#6d56ab", "--"),
        ("Curvature", np.load(out / "curvature.npz")["vm"][:, 0], "#db6327", "-."),
        ("Graded", np.load(out / "graded.npz")["vm"][:, 0], GREEN, "-"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.3), sharex=True, sharey="row")
    fig.subplots_adjust(
        left=0.09, right=0.96, top=0.75, bottom=0.115, wspace=0.07, hspace=0.14
    )
    fig.text(
        0.055,
        0.932,
        "A closer look at the peak, 0.5 mm inside the wall",
        size=18,
        weight="bold",
    )
    fig.text(
        0.055,
        0.876,
        "Dots mark the largest sample of each line. Zero is the FEM peak on the same section.",
        color=GREEN,
        size=12,
    )
    floor, limit = np.inf, 0.0
    for j in range(2):
        pts = xyz[j]
        s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
        length = s[-1] + np.linalg.norm(pts[-1] - pts[0])
        x = (s - s[ref[j].argmax()] + length / 2) % length - length / 2
        order = np.argsort(x)
        upper, lower = axes[:, j]
        upper.set_title(
            ["A    /    right tip", "B    /    left tip"][j], loc="left", weight="bold"
        )
        lower.axhline(0, color=INK, lw=0.9)
        for label, series, color, ls in models:
            y = series[j]
            i = np.argmax(y)
            line = dict(lw=1.85, ls=ls, color=color, label=label)
            upper.plot(x[order], y[order], **line)
            upper.plot(x[i], y[i], "o", ms=6, color=color, mec=PAPER, mew=0.7)
            if series is not ref:
                lower.plot(x[order], (y - ref[j])[order], **line)
        upper.set_xlim(-0.85, 0.85)
        keep = np.abs(x) <= 0.9
        floor = min(floor, ref[j, keep].min())
        limit = max(
            limit, *(np.abs((y[j] - ref[j])[keep]).max() for _, y, *_ in models)
        )
        lower.set_xlabel("Distance along the profile (mm)")
        for ax in (upper, lower):
            ax.grid(color="#b6d2c8", lw=0.6, alpha=0.5)
            ax.axvline(0, color=INK, ls=":", lw=1)
    axes[0, 0].set_ylim(floor - 0.15, ref.max() + 0.10)
    axes[1, 0].set_ylim(-1.12 * limit, 1.12 * limit)
    axes[0, 0].set_ylabel("von Mises (MPa)")
    axes[1, 0].set_ylabel("Spline − FEM (MPa)")
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        loc="upper center",
        bbox_to_anchor=(0.52, 0.864),
        ncol=4,
        frameon=False,
    )
    fig.savefig(out / "auto-profiles.png", dpi=138)
    plt.close(fig)


if __name__ == "__main__":
    fem, out = map(Path, sys.argv[1:])
    rows = json.loads((out / "metrics.json").read_text())["fields"]
    rows["earlier16"] = json.loads(
        (RESULTS / "mixed-matched-five/metrics.json").read_text()
    )["fields"]["earlier16"]
    rows["FEM"] = dict(free_dofs=995340, calculation_s=105.78)
    hierarchy(fem, out, ["earlier16", "curvature", "graded", "gradedWide"], rows)
    stress(
        fem, out, ["FEM", "curvature", "pilot", "wider", "graded", "gradedWide"], rows
    )
    profile_detail(fem, out)
