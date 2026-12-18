"""Frozen P5 postprocessing only, including a matched penalty-only control."""

from pathlib import Path
import sys
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from model import FEM
import nitsche
from assess_collar import assess


def draw(folder):
    with np.load(FEM / "probes.npz") as data:
        x = data["xyz"][:, 0]
    with np.load(folder / "curves.npz") as data:
        ys = [
            ("FEM P5", data["FEM"][:, 0], "#193657", "-"),
            ("Nitsche · 2", data["2-9-2"][:, 0], "#00796c", "-"),
            ("Matched springs", data["2-9-spring"][:, 0], "#ca5421", "--"),
            ("Nitsche · 20", data["2-9-20"][:, 0], "#7e59a0", ":"),
        ]
    plot_windows(folder / "tips.png", x, ys)


def plot_windows(path, x, ys):
    fig, axes = plt.subplots(2, 2, figsize=(10, 6), sharey=True, sharex=True)
    for i, ax in enumerate(axes):
        for j, extreme in enumerate((np.argmin, np.argmax)):
            a = ax[j]
            ix = (extreme(x[i, :, 0]) + np.arange(-100, 101)) % len(x[i])
            s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(x[i, ix], axis=0), axis=1))]
            s -= s[100]
            for label, y, col, style in ys:
                a.plot(
                    s,
                    y[i, ix],
                    style,
                    color=col,
                    label=label,
                    lw=2 if style == "-" else 1.5,
                )
            if i == 0:
                a.set_title(["Left tip", "Right tip"][j], weight="bold")
            if j == 0:
                a.set_ylabel("Section " + ("AB"[i]) + "  •  von Mises (MPa)")
            a.grid(alpha=0.22)
            a.spines[["top", "right"]].set_visible(False)
    fig.supxlabel(
        "Distance along the 0.5 mm probe line from the local x extremum (mm)",
        fontsize=10,
    )
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        loc="upper center",
        ncols=len(ys),
        frameon=False,
    )
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    fig.savefig(path, dpi=165)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    assess(folder, nitsche.experiment.prepare(), nitsche.runs)
    draw(folder)
