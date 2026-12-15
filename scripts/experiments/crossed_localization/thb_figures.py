"""Shared windows and scales for fixed-grid, THB and FEM data."""

import json
from pathlib import Path
import sys
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from figures import (
    baseline_counts,
    palette,
    ink,
    green,
    orange,
    gray,
    paper,
    Y,
    extrema,
)


def labels(fem, refined):
    orig_n, fem_n = baseline_counts(fem)
    if int(refined["fem_dofs"]) != fem_n:
        raise ValueError("The plotted FEM must match the comparison")
    return [
        f"Original C¹ · {orig_n:,}",
        f"THB · {int(refined['dofs']):,}",
        f"FEM · {fem_n:,}",
    ]


def maps(fem, refined, out):
    fig = plt.figure(figsize=(14, 10))
    fig.text(0.055, 0.939, "The peak moves back to the tip", size=23, weight="bold")
    fig.text(
        0.055,
        0.898,
        "von Mises stress   /   XZ sections   /   0.05 mm pitch   /   rings mark the largest sample in each window",
        size=13,
        color=gray,
    )
    for j, y in enumerate(Y):
        data = np.load(fem / f"P5-cut{j}.npz")
        x, z = data["x"], data["z"]
        original, thb, ref = data["q"], refined[f"cut{j}"], data["f"]
        assert np.isfinite(thb).sum() == np.isfinite(ref).sum()
        left = 0.055 + 0.481 * j
        fig.text(left, 0.844, f"Y = {y:g} mm", weight="bold", size=16, color=green)
        for i, (label, v) in enumerate(
            zip(
                [k + " free DOFs" for k in labels(fem, refined)] + ["THB − FEM"],
                [original, thb, ref, thb - ref],
            )
        ):
            bottom = 0.664 - 0.187 * i
            ax = fig.add_axes([left, bottom, 0.414, 0.145])
            m = ax.imshow(
                v,
                origin="lower",
                extent=[
                    x.min() - 0.025,
                    x.max() + 0.025,
                    z.min() - 0.025,
                    z.max() + 0.025,
                ],
                cmap=palette if i < 3 else "RdBu_r",
                interpolation="nearest",
                vmin=0 if i < 3 else -0.25,
                vmax=16 if i < 3 else 0.25,
                aspect="equal",
            )
            if i < 3:
                vm = m
                r, c = np.unravel_index(np.nanargmax(v), v.shape)
                for col, w in [(ink, 3.8), (paper, 1.8)]:
                    ax.plot(x[c], z[r], marker="o", mfc="none", mec=col, mew=w, ms=10)
                text = f"{np.nanmax(v):.3f} MPa"
            else:
                text = f"max |Δ|   {np.nanmax(abs(v)):.3f} MPa"
            ax.set_title(label, loc="left", pad=5, fontsize=12)
            ax.set_title(
                text, loc="right", pad=5, fontsize=11, color=gray, weight="normal"
            )
            ax.set_ylabel("Z (mm)")
            ax.tick_params(labelsize=9, labelbottom=i == 3)
            if i == 3:
                ax.set_xlabel("X (mm)")
    for im, left, title in [
        (vm, 0.064, "Stress   /   rows 1–3   (MPa)"),
        (m, 0.545, "Signed difference   /   row 4   (MPa)"),
    ]:
        fig.text(left, 0.045, title, weight="bold", size=11)
        cb = fig.colorbar(
            im, cax=fig.add_axes([left, 0.023, 0.386, 0.011]), orientation="horizontal"
        )
        cb.ax.tick_params(labelsize=9)
    fig.savefig(out / "maps.png", dpi=150, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)


def traces(fem, refined, out):
    p = np.load(fem / "probes.npz")
    f = np.load(fem / "P5-probes.npy")
    fig, axes = plt.subplots(2, 2, figsize=(13, 7.1), sharex=True, sharey=True)
    fig.subplots_adjust(
        left=0.085, right=0.97, bottom=0.15, top=0.752, hspace=0.22, wspace=0.10
    )
    fig.text(0.052, 0.93, "Stress at 0.5 mm depth", size=22, weight="bold")
    fig.text(
        0.052,
        0.875,
        "Counts are free displacement DOFs. Zero marks the station nearest each tip’s tightest bend.",
        size=12,
        color=gray,
    )
    styles = [
        dict(c=gray, lw=2, ls="--"),
        dict(c=green, lw=3),
        dict(c=orange, lw=1.6, ls=(0, (4, 2))),
    ]
    fig.legend(
        handles=[
            Line2D([], [], **style, label=legend)
            for style, legend in zip(styles, labels(fem, refined))
        ],
        loc="upper right",
        bbox_to_anchor=(0.98, 0.986),
        fontsize=10,
        ncol=3,
        frameon=False,
    )
    peaks = extrema()["sketch"]
    for i in range(2):
        center = np.argmin(np.linalg.norm(p["xz"] - peaks[1 - i][:2], axis=1))
        s = p["s"]
        period = s[0] + s[-1]
        d = (s - s[center] + period / 2) % period - period / 2
        order = np.argsort(d)
        for j, y in enumerate(Y):
            ax = axes[j, i]
            ax.grid(color="#e0e9e4")
            ax.axvline(0, color=ink, lw=0.9)
            ax.set(
                xlim=(-6, 6),
                ylim=(0, 7.4),
                yticks=[0, 2, 4, 6],
                xticks=np.arange(-6, 7, 2),
            )
            for vals, style in zip([p["iga"], refined["profiles"], f], styles):
                ax.plot(d[order], vals[j, 0, order], **style)
            if j == 0:
                ax.set_title(
                    ["Left tip   /   R ≈ 1.36 mm", "Right tip   /   R ≈ 1.01 mm"][i],
                    size=13,
                    loc="left",
                    pad=10,
                )
            if i == 0:
                ax.set_ylabel(f"Y = {y:g} mm\nvon Mises (MPa)")
            if j == 1:
                ax.set_xlabel("Signed arc length  (mm)")
    fig.text(
        0.065,
        0.03,
        "The contour runs from left to right along the lower wall and returns along the upper wall. Each complete profile contains 2,224 stations.",
        size=10,
        color=gray,
    )
    fig.savefig(out / "traces.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    fem, solution, out = map(Path, sys.argv[1:])
    out.mkdir(exist_ok=True, parents=True)
    with np.load(solution) as refined:
        if "dofs" not in refined:
            # Older plot archives keep the THB count in their sibling report.
            dofs = json.loads(solution.with_suffix(".json").read_bytes())["dofs"]
            refined = dict(**refined, dofs=dofs, fem_dofs=baseline_counts(fem)[1])
        maps(fem, refined, out)
        traces(fem, refined, out)
