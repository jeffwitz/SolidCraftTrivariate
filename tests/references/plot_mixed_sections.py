"""Reproduce the two-cut section illustration from the rounded history."""

import sys
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle

from mixed_physical import extract, grids
from mixed_sections import bounds, full_cells

INK = "#143c37"
GREEN = "#037960"
MINT = "#d9eee6"
RUST = "#c35419"
PAPER = "#fffdf9"


def section(m, x):
    # Return the actual YZ partitions at a station inside the flat end.
    for piece in m["sections"]:
        if piece[0, 0] <= x < piece[0, -1]:
            net = np.array(piece, float)

            def at(t):
                s = 1 - t
                return net @ np.array([s**3, 3 * s * s * t, 3 * s * t * t, t**3])

            _, a, b, z, h = at(brentq(lambda t: at(t)[0] - x, 0, 1))
            yield [(a, z), (b, z), (b, h), (a, h)]
    for cap in m["caps"]:
        z, h, p, q, u, v, a, b, c, d = np.array(cap, float)
        if p <= x < q:
            assert u <= x < v
            th = np.linspace(0, np.pi / 2, 41)
            elev = z + (h - z) * np.sin(th)

            def edge(lo, hi):
                return list(zip(lo + (hi - lo) * (1 - np.cos(th)), elev))

            yield edge(a, c) + edge(b, d)[::-1]


def draw(partial, closed, output):
    _, masks, lay = grids(partial, 9, True)
    low, high = map(lambda z: np.array(z, float), bounds(partial))
    levels = [
        (rows, full_cells(partial, m.shape), (high - low) / m.shape)
        for m, rows in zip(masks, lay["rows"])
    ]
    fig = plt.figure(figsize=(11.4, 8.35), facecolor=PAPER)

    def label(x, y, s, weight="normal", color=INK, size=11, ha="left"):
        fig.text(x, y, s, ha=ha, va="center", weight=weight, color=color, fontsize=size)

    label(0.04, 0.952, "One solid, three ways to divide the work", "bold", size=19)
    label(
        0.04,
        0.907,
        "Parallel YZ sections through the two crossed cuts. White gaps are voids.",
    )
    columns = [0.296, 0.57, 0.844]
    for x, title, sub in zip(
        columns,
        ["Native sections", "After closure", "Physical THB grid"],
        ["Partial interfaces", "Added lines in orange", "Proven full cells in green"],
    ):
        label(x, 0.845, title, "bold", GREEN, 13, "center")
        label(x, 0.81, sub, size=10, ha="center")
    for row, (station, desc) in enumerate([(24, "Lateral cut"), (0, "Both cuts")]):
        y0 = 0.452 - 0.359 * row
        label(0.04, y0 + 0.188, f"X = {station} mm", "bold", size=12)
        label(0.04, y0 + 0.154, desc, size=10)
        shapes = list(section(partial, station))
        net = list(section(closed, station))
        for col, x in enumerate(columns):
            ax = fig.add_axes([x - 0.125, y0, 0.25, 0.33], aspect="equal")
            ax.set(
                xlim=(low[1] - 0.5, high[1] + 0.5), ylim=(low[2] - 0.5, high[2] + 0.5)
            )
            ax.axis("off")
            for poly in shapes:
                ax.add_patch(
                    Polygon(poly, fc=MINT, ec=INK if col < 2 else "none", lw=0.95)
                )
            if col == 1:
                for poly in net:
                    ax.add_patch(Polygon(poly, fc="none", ec=RUST, lw=1.6))
                for poly in shapes:
                    ax.add_patch(Polygon(poly, fc="none", ec=INK, lw=1.6))
            if col == 2:
                for rows, full, h in levels:
                    for i, j, k in rows[rows[:, 0] == int((station - low[0]) / h[0])]:
                        ax.add_patch(
                            Rectangle(
                                (low[1] + j * h[1], low[2] + k * h[2]),
                                h[1],
                                h[2],
                                fc="#69bda3" if full[i, j, k] else "none",
                                ec=INK,
                                lw=0.6,
                            )
                        )
    label(
        0.04,
        0.049,
        "Both greens show material. Only dark green cells receive analytical moments.",
        size=10,
    )
    fig.savefig(output, dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    src, kernel, output = map(Path, sys.argv[1:])
    draw(extract(kernel, src, "partial"), extract(kernel, src, "direct"), output)
