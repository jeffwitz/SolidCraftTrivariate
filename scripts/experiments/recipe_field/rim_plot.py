"""Draw geometry, near-field stress and common-contact traction diagnostics."""

import json
from itertools import combinations
from pathlib import Path
import sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from maps import geometry as cube
from rim_elements import geometry, tet_vertices
from rim_space import sectors
from rim_split import partition, FAN
from travel import setup

INK = "#12364d"
MUTED = "#436784"
GRID = "#d8e6ed"
COLORS = ["#256495", "#048279", "#985737", "#7043aa"]
LITE = ["#c5deef", "#a8e3d6", "#f6d2a8", "#dacaec"]
NAMES = ["H   Three hexes", "W   One prism", "M   Three tetrahedra", "R   Four prisms"]


def outline(points):
    return np.vstack(
        [np.linspace(p, q, 64) for p, q in zip(points, np.roll(points, -1, axis=0))]
    )


def meridian(ax, idx, s, sec):
    a, b, c = sec.xyz[0]
    vec = np.array([b - a, c - a])
    proj = vec.T / np.sum(vec**2, axis=1)
    patches = []
    if idx == 0:
        p = outline(np.array([[0, 0], [1, 0], [1, 1], [0, 1]]))
        x = np.column_stack([p, np.full(len(p), 0.5)])
        for e in sec.old:
            patches.append((cube(s.mesh.nets[e], x)[0] - a) @ proj)
    else:
        vertices = partition(sec)
        for tri in FAN if idx == 3 else [(0, 1, 2)]:
            p = outline(vertices[list(tri)])
            x = np.column_stack([p, np.full(len(p), 0.5)])
            patches.append((geometry(sec.xyz, x)[0] - a) @ proj)
    for points in patches:
        ax.fill(*points.T, facecolor=LITE[idx], edgecolor=INK, lw=1.3)
    for radius in (0.45, 0.8):
        theta = np.deg2rad([12, 28, 44, 60, 76])
        ax.scatter(
            radius * np.cos(theta),
            radius * np.sin(theta),
            s=18,
            facecolor=COLORS[idx],
            edgecolor="white",
            linewidth=0.75,
            zorder=3,
        )
    ax.set(xlim=(-0.05, 1.05), ylim=(-0.05, 1.05), aspect="equal")
    ax.axis("off")


def tets(ax):
    # Exploded in sweep direction. Illustrate restrictions, not a physical gap.
    p = np.array(
        [[[0, 0, 0], [1, 0, -0.55], [0, 1, 0]], [[0, 0, 1], [1, 0, 1], [0, 1, 1]]]
    )
    for k in (2, 1, 0):
        corners = tet_vertices(k)
        for j, face in enumerate(combinations(range(4), 3)):
            y = geometry(p, outline(corners[list(face)]))[0]
            z = y[:, 2] + k * 0.55
            ax.fill(
                y[:, 0] + 0.48 * z,
                y[:, 1] + 0.28 * z,
                facecolor=LITE[2],
                edgecolor=INK,
                lw=0.95,
                alpha=0.60,
            )
    ax.set_aspect("equal")
    ax.axis("off")


def chart(ax, title, first, second, labels, unit):
    top = max(first + second)
    ys = np.arange(4)[::-1]
    for y, col, a, b in zip(ys, COLORS, first, second):
        ax.plot([a, b], [y, y], color=GRID, lw=2.2)
        for x, sym in ((a, "o"), (b, "D")):
            ax.scatter(
                x,
                y,
                s=49,
                color=col,
                marker=sym,
                zorder=4,
                edgecolor="white",
                linewidth=0.7,
            )
            ax.text(
                x,
                y + (0.23 if x == max(a, b) else -0.25),
                f"{x:.2f}",
                ha="center",
                va="center",
                color=col,
                fontsize=9,
            )
    for sym, label in zip(("o", "D"), labels):
        ax.plot([], [], marker=sym, ls="none", color=INK, label=label)
    ax.set(
        yticks=ys,
        yticklabels=["H", "W", "M", "R"],
        ylim=(-0.55, 3.55),
        xlim=(0, top * 1.10),
        xlabel=unit,
    )
    ax.set_title(title, loc="left", fontweight="bold", pad=12, color=INK, fontsize=12)
    ax.grid(axis="x", color=GRID)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.21), frameon=False, ncol=2)


def plot(folder):
    rows = json.loads((folder / "scores.json").read_text())
    plt.rcParams.update(
        {
            "text.color": INK,
            "font.size": 10,
            "axes.labelcolor": MUTED,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
        }
    )
    s, _ = setup(False)
    sec = next(sec for sec in sectors(s) if not sec.tapered)
    fig = plt.figure(figsize=(12, 7.6))
    fig.text(
        0.044,
        0.947,
        "Curved C⁰ elements   /   What changes inside the fillet?",
        fontsize=20,
        weight="bold",
    )
    fig.text(
        0.045,
        0.903,
        "Crossed spline cuts   •   Original body and loading surfaces retained   •   Dots: the ten section probes at each axial station",
        color=MUTED,
        fontsize=11,
    )
    for i, name in enumerate(NAMES):
        ax = fig.add_axes([0.036 + i * 0.237, 0.60, 0.21, 0.21])
        fig.text(
            0.141 + i * 0.237,
            0.843,
            name,
            ha="center",
            fontsize=12,
            weight="bold",
            color=COLORS[i],
        )
        if i == 2:
            tets(ax)
        else:
            meridian(ax, i, s, sec)
    fig.text(
        0.5,
        0.563,
        "H, W, R: actual meridians.   M: schematic exploded miter only; all straight strips are W.",
        ha="center",
        color=MUTED,
    )
    near = rows["P"]["groups"]["straight"]["graded"]
    local = [
        [100 * near["relative_to_fine"][k][metric] for k in "HWMR"]
        for metric in ("vm", "tensor")
    ]
    chart(
        fig.add_axes([0.07, 0.20, 0.39, 0.273]),
        "Pressure   /   Straight strips vs finer FEM",
        *local,
        ["von Mises", "Stress tensor"],
        "Relative difference (%)",
    )
    jump = [[rows[load]["overall"][k]["contact_rms"] for k in "HWMR"] for load in "PU"]
    chart(
        fig.add_axes([0.56, 0.20, 0.39, 0.273]),
        "Traction jump   /   Same two contact legs",
        *jump,
        ["Pressure", "Uniform travel"],
        "Area-weighted RMS (MPa)",
    )
    fig.text(
        0.5,
        0.032,
        "Only the straight strips under pressure clear the 5% FEM spread screen.   No stress averaging.   Neither plot bounds peak error.",
        ha="center",
        color=MUTED,
    )
    fig.savefig(folder / "comparison.png", dpi=166)
    plt.close(fig)


if __name__ == "__main__":
    plot(Path(sys.argv[1]))
