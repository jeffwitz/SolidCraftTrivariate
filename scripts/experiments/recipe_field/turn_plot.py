"""Plot the eight fixed VM metrics and inspect both physical ends of the last line."""

from pathlib import Path
import sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from readout import vm
from compare import data
from turn_audit import dump

INK = "#132f46"
CURVES = {
    "P5": ("FEM P5", INK, "-"),
    "P4": ("FEM P4", "#8d97a6", ":"),
    "q8": ("Immersed native", "#654caa", "--"),
    "host": ("Immersed B-rep", "#2e77b7", "-."),
    "L2q6": ("Fitted L2", "#d47727", ":"),
    "Tq6": ("Fitted L3", "#008675", "-"),
}


def lobes(root):
    # Post hoc explanation, no new selection or acceptance metric.
    raw = np.load(root / "control.npz")
    fitted = np.load(root / "stresses.npz")
    x = raw["xyz"][-1, -1]
    y = {k: vm((raw[k] if k in raw else fitted[k])[-1, -1]) for k in CURVES}
    side = x[:, 0] < 0.5 * (x[:, 0].min() + x[:, 0].max())
    peaks = {}
    for key, v in y.items():
        idx = np.array([np.argmax(np.where(h, v, -np.inf)) for h in (side, ~side)])
        ref = np.array(peaks["P5"]["stations"] if key != "P5" else idx)
        peaks[key] = dict(
            stations=idx.tolist(),
            vm_mpa=v[idx].tolist(),
            position_error_mm=np.linalg.norm(x[idx] - x[ref], axis=1).tolist(),
        )
    return x, y, peaks


def error_plot(ax, result):
    base = result["reference"] | result["fitted"]
    held = result["reserved"]
    ax.axhspan(3.5, 7.5, color="#eff6fa")
    for k, shift, symbol in [
        ("P4", -0.28, "|"),
        ("q8", -0.14, "s"),
        ("host", 0, "^"),
        ("L2q6", 0.14, "D"),
        ("Tq6", 0.28, "o"),
    ]:
        values = 100 * np.array([base[k]["vm"], held[k]["vm"]]).ravel()
        ax.scatter(
            values, np.arange(8) + shift, s=44, color=CURVES[k][1], marker=symbol
        )
    ax.set_yticks(
        np.arange(8),
        [
            "A   /   0.50",
            "A   /   1.00",
            "B   /   0.50",
            "B   /   1.00",
            "C   /   0.50",
            "C   /   0.75",
            "D   /   0.50",
            "D   /   0.75",
        ],
    )
    ax.set_ylim(7.5, -0.5)
    ax.set_xlim(left=0)
    ax.set_xlabel("Relative difference to FEM P5 (%)")
    ax.set_title("Profile norms   /   offset in mm", loc="left", weight="bold", pad=14)
    ax.grid(axis="x", color="#d4e0ea", lw=0.8)
    ax.set_axisbelow(True)


def plot(root):
    x, values, peaks = lobes(root)
    dump(root, "lobes", peaks)
    s = np.r_[0.0, np.linalg.norm(np.diff(x, axis=0), axis=-1).cumsum()]
    period = s[-1] + np.linalg.norm(x[0] - x[-1])
    plt.rcParams.update(
        {
            "text.color": INK,
            "font.size": 10,
            "axes.labelcolor": INK,
            "axes.titlecolor": INK,
            "axes.edgecolor": "#c3d2db",
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig = plt.figure(figsize=(14, 6))
    cells = fig.add_gridspec(
        1,
        3,
        left=0.088,
        right=0.98,
        top=0.715,
        bottom=0.18,
        wspace=0.31,
        width_ratios=[1.29, 1, 1],
    )
    error_plot(fig.add_subplot(cells[0]), data(root / "metrics.json"))
    for i, desc in enumerate(("Left end", "Right end")):
        ax = fig.add_subplot(cells[i + 1])
        dist = (s - s[peaks["P5"]["stations"][i]] + period / 2) % period - period / 2
        for key, (title, col, style) in CURVES.items():
            v = values[key]
            p = peaks[key]["stations"][i]
            j = dist.argsort()
            j = j[abs(dist[j]) < 1.6]
            ax.plot(
                dist[j],
                v[j],
                label=title,
                color=col,
                ls=style,
                lw=2 if key in ["Tq6", "P5"] else 1.4,
            )
            ax.scatter(dist[p], v[p], color=col, s=20, zorder=6)
        ax.set_title("D   /   0.75 mm   /   " + desc, loc="left", weight="bold", pad=14)
        ax.set(
            xlim=(-1.5, 1.5),
            ylim=(4.78, 5.55),
            xlabel="Distance from local FEM P5 peak (mm)",
        )
        ax.grid(axis="y", color="#d4e0ea", lw=0.8)
        if i == 0:
            ax.set_ylabel("Von Mises stress (MPa)")
    fig.text(
        0.029,
        0.905,
        "Crossed spline cuts   /   Profile accuracy and competing peaks",
        weight="bold",
        size=18,
    )
    fig.legend(
        *ax.get_legend_handles_labels(),
        loc="center left",
        ncol=6,
        bbox_to_anchor=(0.021, 0.83),
        frameon=False,
    )
    fig.text(
        0.029,
        0.036,
        "Shaded: four reserved lines. Right panels: the two ends of the same line. Dots show unshifted local maxima. Fitted fields: Gauss 6. No averaging.",
        color="#41647c",
    )
    fig.savefig(root / "profiles.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    plot(Path(sys.argv[1]))
