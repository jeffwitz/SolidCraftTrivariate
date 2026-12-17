"""Common-scale maps and complete profiles for the frozen support comparison."""

import json
from pathlib import Path
import sys
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

INK = "#143c37"
GREEN = "#00765f"
PAPER = "#fffdf9"
ORANGE = "#bd4c19"
RAMP = LinearSegmentedColormap.from_list(
    "stress",
    ["#edf5ef", "#8cd6c1", "#23998f", "#245776", "#544779", "#c24844", "#ffbe44"],
)
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.edgecolor": "#acc4b9",
        "figure.facecolor": PAPER,
        "axes.facecolor": PAPER,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def maps(fem, out, stats, i):
    d = np.load(fem / f"P5-cut{i}.npz")
    x, z = d["x"], d["z"]
    fig, axes = plt.subplots(5, 2, figsize=(13, 13.3))
    fig.subplots_adjust(
        left=0.065, bottom=0.07, right=0.979, top=0.9, hspace=0.37, wspace=0.10
    )
    fig.text(
        0.05, 0.963, f"Two cuts   /   Y = {float(d['y']):g} mm", size=21, weight="bold"
    )
    fig.text(
        0.05,
        0.936,
        "von Mises stress in MPa     ·     0.05 mm sampling     ·     Crosses mark the maximum on this section",
        color=GREEN,
    )
    fields = [("fem", "FEM reference"), ("published", "Earlier atlas  /  THB depth 5")]
    for n in (9, 15):
        for prefix, kind in [("uniform", "Uniform"), ("thb", "Local THB")]:
            fields.extend(
                [
                    (
                        f"{prefix}{n}-{choice}",
                        f"Mixed atlas  /  {kind} {n}  /  {choice}",
                    )
                    for choice in ["shared", "split"]
                ]
            )
    for ax, (key, title) in zip(axes.flat, fields, strict=True):
        if key == "fem":
            m = d["f"]
            dofs = stats["reference"]["levels"]["P5"]["free"]
        else:
            r = stats["fields"][key]
            if "refusal" in r:
                ax.text(0.05, 0.5, title + "\n" + r["refusal"], transform=ax.transAxes)
                ax.set_axis_off()
                continue
            dofs = r["free_dofs"]
            m = np.load(out / (key + ".npz"))["maps"][i]
        j, k = np.unravel_index(np.nanargmax(m), m.shape)
        im = ax.imshow(
            m,
            origin="lower",
            extent=[x[0] - 0.025, x[-1] + 0.025, z[0] - 0.025, z[-1] + 0.025],
            vmin=0,
            vmax=16,
            cmap=RAMP,
            interpolation="nearest",
        )
        ax.plot(x[k], z[j], "+", color="white", ms=13, mew=3)
        ax.plot(x[k], z[j], "+", color=INK, ms=12, mew=1.6)
        ax.set_title(title, loc="left", fontweight="bold", fontsize=11)
        ax.set_title(
            f"{dofs:,} DOFs",
            loc="right",
            color=GREEN,
            fontsize=10,
        )
        ax.text(
            0.975,
            0.06,
            f"{m[j, k]:.2f} MPa",
            ha="right",
            transform=ax.transAxes,
            weight="bold",
            fontsize=10,
            bbox=dict(edgecolor="none", facecolor=PAPER, pad=2),
        )
        ax.set_yticks([25, 30, 35, 40])
        if ax in axes[-1]:
            ax.set_xlabel("X (mm)")
        else:
            ax.set_xticks([])
        if ax in axes[:, 0]:
            ax.set_ylabel("Z (mm)")
        else:
            ax.set_yticklabels([])
    bar = fig.colorbar(
        im,
        cax=fig.add_axes([0.658, 0.938, 0.313, 0.014]),
        orientation="horizontal",
        ticks=np.arange(0, 17, 2),
    )
    bar.outline.set_visible(False)
    fig.savefig(out / f"plane-{i}.png", dpi=154)
    plt.close(fig)


def traces(fem, out, stats):
    p = np.load(fem / "probes.npz")
    s = p["s"]
    fig, axes = plt.subplots(2, 2, figsize=(14, 7.3), sharex=True, sharey=True)
    fig.subplots_adjust(
        left=0.065, bottom=0.16, right=0.98, top=0.795, hspace=0.27, wspace=0.07
    )
    fig.text(0.05, 0.93, "Stress around the opening", size=21, weight="bold")
    fig.text(
        0.05,
        0.875,
        "0.5 mm inside the material   /   2,224 stations per section   /   All spline fields use immersed Q2 displacements",
        color=GREEN,
        fontsize=12,
    )
    for row, n in enumerate([9, 15]):
        for i in [0, 1]:
            ax = axes[row, i]
            ax.set_title(
                f"Local THB    n = {n}      /      Y = {p['xyz'][i, 0, 0, 1]:g} mm",
                loc="left",
                weight="bold",
            )
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#d6e0d9")
            for key, label, color, ls in [
                (f"thb{n}-shared", "Mixed atlas · shared", "#797396", "-"),
                (f"thb{n}-split", "Mixed atlas · split", ORANGE, "-"),
                ("published", "Earlier atlas · THB depth 5", GREEN, "-"),
                ("fem", "FEM", INK, "--"),
            ]:
                if key == "fem":
                    val = np.load(fem / "P5-probes.npy")
                elif "refusal" in stats["fields"][key]:
                    continue
                else:
                    val = np.load(out / (key + ".npz"))["vm"]
                ax.plot(
                    s,
                    val[i, 0],
                    label=label,
                    color=color,
                    ls=ls,
                    lw=2.2 if key != "fem" else 1.6,
                )
            ax.set_xlim(0, s[-1])
            ax.set_ylim(bottom=0)
            if row:
                ax.set_xlabel("Arc length along the wall (mm)")
            if not i:
                ax.set_ylabel("von Mises (MPa)")
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        loc="lower center",
        ncol=4,
        frameon=False,
    )
    fig.savefig(out / "profiles.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    fem, out = map(Path, sys.argv[1:])
    stats = json.loads((out / "metrics.json").read_text())
    for i in [0, 1]:
        maps(fem, out, stats, i)
    traces(fem, out, stats)
