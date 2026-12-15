"""Compare the physical sections and the fixed probes on shared scales."""

import json
from pathlib import Path
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from curvature import extrema
from profiles import A, Y

ink = "#193e39"
paper = "#fffefa"
green = "#008065"
orange = "#bf4a1b"
gray = "#4c6562"
palette = LinearSegmentedColormap.from_list(
    "stress",
    [
        "#182a59",
        "#176799",
        "#209fb3",
        "#70ccaf",
        "#d4e884",
        "#f9c844",
        "#ea6b30",
        "#af2432",
        "#65072a",
    ],
)
plt.rcParams.update(
    {
        "figure.facecolor": paper,
        "axes.facecolor": paper,
        "text.color": ink,
        "axes.edgecolor": "#9eb4ab",
        "axes.labelcolor": ink,
        "xtick.color": gray,
        "ytick.color": gray,
        "font.size": 11,
        "axes.titleweight": "bold",
        "axes.spines.right": False,
        "axes.spines.top": False,
    }
)


def baseline_counts(folder=Path(".")):
    iga = json.loads((A / "grid21q12.json").read_bytes())["free_dofs"]
    fem = json.loads((folder / "P5.json").read_bytes())["free"]
    return iga, fem


def cut(j):
    iga_n, fem_n = baseline_counts()
    a = np.load(f"P5-cut{j}.npz")
    x, z = a["x"], a["z"]
    q, f = a["q"], a["f"]
    qq, ff = np.nanargmax(q), np.nanargmax(f)

    def xy(i):
        row, col = np.unravel_index(i, q.shape)
        return x[col], z[row]

    pa, pb = xy(qq), xy(ff)
    fig = plt.figure(figsize=(14, 8))
    fig.text(0.054, 0.946, "Where does the stress concentrate?", size=23, weight="bold")
    fig.text(
        0.054,
        0.898,
        f"Undeformed XZ section   /   Y = {Y[j]:g} mm   /   0.05 mm between samples   /   identical colours in all four views",
        size=13,
        color=gray,
    )
    p = np.load("probes.npz")

    def draw(ax, v, zoom):
        m = ax.imshow(
            v,
            origin="lower",
            extent=[x[0] - 0.025, x[-1] + 0.025, z[0] - 0.025, z[-1] + 0.025],
            vmin=0,
            vmax=16,
            cmap=palette,
            interpolation="nearest",
            rasterized=True,
        )
        ax.plot(*p["xz"].T, lw=0.75, c=ink)
        if zoom:
            ax.set(
                xlim=(27.6, 34.8),
                ylim=(28.7, 34),
                xticks=[28, 30, 32, 34],
                yticks=[29, 31, 33],
            )
            for point, label in zip([pa, pb], ["A", "B"]):
                ax.scatter(
                    *point, facecolors="none", edgecolor="#111", s=74, lw=2.7, zorder=3
                )
                ax.scatter(
                    *point, facecolors="none", edgecolor="white", s=74, lw=1.5, zorder=4
                )
                ax.annotate(
                    label,
                    point,
                    xytext=(-18, 5) if label == "B" else (-16, -14),
                    textcoords="offset points",
                    weight="bold",
                )
            ax.annotate(
                "Tightest sketch bend",
                extrema()["sketch"][0][:2],
                xytext=(27.95, 30.05),
                fontsize=9,
                weight="bold",
                color=ink,
                arrowprops=dict(
                    arrowstyle="->", color=ink, connectionstyle="arc3,rad=.18"
                ),
            )
        else:
            ax.set(
                xlim=(x[0], x[-1]),
                ylim=(z[0], z[-1]),
                xticks=[-10, 0, 10, 20, 30],
                yticks=[25, 30, 35, 40],
            )
            ax.add_patch(
                plt.Rectangle(
                    (27.6, 28.7), 7.2, 5.3, fill=False, lw=1.4, ls="--", ec="white"
                )
            )
        return m

    for i, (v, title) in enumerate(
        [
            (q, f"IGA C¹   ·   {iga_n:,} free DOFs"),
            (f, f"FEM with local P3   ·   {fem_n:,} free DOFs"),
        ]
    ):
        ax = fig.add_axes([0.055 + 0.48 * i, 0.541, 0.415, 0.268])
        m = draw(ax, v, False)
        ax.set_title(title, loc="left", pad=12, size=13)
        if i == 0:
            ax.set_ylabel("Z  (mm)")
        ax = fig.add_axes([0.052 + 0.264 * i, 0.088, 0.23, 0.287])
        draw(ax, v, True)
        ax.set_title(
            ["IGA    /    right tip", "FEM    /    right tip"][i],
            loc="left",
            size=12,
            pad=8,
        )
        ax.set_xlabel("X  (mm)")
        if i == 0:
            ax.set_ylabel("Z  (mm)")
    ax = fig.add_axes([0.60, 0.085, 0.362, 0.31])
    ax.axis("off")
    ax.text(0, 0.94, "Same physical points", size=16, weight="bold")
    for pos, label in zip([0.0, 0.47, 0.77], ["X, Z  (mm)", "IGA", "FEM"]):
        ax.text(pos, 0.76, label, weight="bold", color=gray)
    for h, idx, name in [(0.57, qq, "A"), (0.4, ff, "B")]:
        xx, zz = xy(idx)
        ax.text(0, h, f"{name}   {xx:.2f}, {zz:.2f}", size=12)
        ax.text(0.47, h, f"{q.flat[idx]:.2f}", weight="bold", size=13)
        ax.text(0.77, h, f"{f.flat[idx]:.2f}", weight="bold", size=13)
    for h in [0.70, 0.33]:
        ax.axhline(h, lw=1, color="#c1d5ca")
    ax.text(
        0,
        0.17,
        f"{np.linalg.norm(np.subtract(pa, pb)):.2f} mm between section peaks",
        size=13,
        color=orange,
        weight="bold",
    )
    ax.text(
        0, 0.01, "Grid samples only. No nodal stress averaging.", size=10, color=gray
    )
    cb = fig.colorbar(
        m,
        cax=fig.add_axes([0.235, 0.451, 0.525, 0.014]),
        orientation="horizontal",
        ticks=np.arange(0, 17, 2),
    )
    cb.ax.tick_params(labelsize=9)
    fig.text(0.055, 0.448, "von Mises  (MPa)", weight="bold")
    fig.text(0.792, 0.448, "X and Z in mm", color=gray, size=10)
    fig.savefig(f"section-{j}.png", dpi=154)
    plt.close(fig)


def traces():
    iga_n, fem_n = baseline_counts()
    p = np.load("probes.npz")
    f = np.load("P5-probes.npy")
    q = p["iga"]
    fig, axes = plt.subplots(2, 2, figsize=(13, 7), sharex=True, sharey=True)
    fig.subplots_adjust(
        left=0.076, right=0.962, bottom=0.145, top=0.788, hspace=0.235, wspace=0.10
    )
    fig.text(0.054, 0.933, "Stress along the cut", size=21, weight="bold")
    fig.text(
        0.054,
        0.875,
        "0.5 mm into the material   /   abscissa along the wall   /   zero at the nearest station to maximum sketch curvature",
        color=gray,
        size=12,
    )
    artists = [
        Line2D([], [], c=green, lw=2.5, label=f"IGA · {iga_n:,} free DOFs"),
        Line2D([], [], c=orange, lw=2.5, label=f"FEM · {fem_n:,} free DOFs"),
        Line2D([], [], c=ink, ls="--", label="Maximum curvature"),
    ]
    peaks = extrema()["sketch"]
    for i in range(2):
        center = np.argmin(np.linalg.norm(p["xz"] - peaks[1 - i][:2], axis=1))
        s = p["s"]
        period = s[0] + s[-1]
        d = (s - s[center] + period / 2) % period - period / 2
        order = np.argsort(d)
        for j, y in enumerate(Y):
            ax = axes[j, i]
            ax.set_axisbelow(True)
            ax.grid(color="#e0e9e4")
            ax.axvline(0, color=ink, ls="--", lw=1.2)
            ax.set(
                xlim=(-6, 6),
                ylim=(0, 7.4),
                yticks=[0, 2, 4, 6],
                xticks=np.arange(-6, 7, 2),
            )
            for vals, color in [(q[j, 0], green), (f[j, 0], orange)]:
                ax.plot(d[order], vals[order], color=color, lw=2.2)
                idx = np.where(abs(d) < 6, vals, 0).argmax()
                ax.scatter(d[idx], vals[idx], c=color, s=52, zorder=3, edgecolor=paper)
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
    fig.legend(
        handles=artists,
        ncol=3,
        frameon=False,
        bbox_to_anchor=(0.975, 0.995),
        loc="upper right",
        fontsize=10,
    )
    fig.text(
        0.062,
        0.025,
        "The contour runs from left to right along the lower wall and returns along the upper wall. Dots mark local sample maxima.",
        size=10,
        color=gray,
    )
    fig.savefig("traces.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    cut(0)
    cut(1)
    traces()
