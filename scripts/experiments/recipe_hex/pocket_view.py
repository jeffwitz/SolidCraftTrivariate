"""Draw two true horizontal sections from the blind-pocket readback."""

from fractions import Fraction
import json
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

from pocket import OUT
from view import arc, plt

INK = "#173447"
PALETTE = ["#7ddac7", "#d8e6f4", "#ffe2ab", "#ffb96a"]


def meshes(tag):
    cells = {}
    for rec in map(json.loads, (OUT / f"{tag}.jsonl").read_text().splitlines()):
        data = np.array([[float(Fraction(v)) for v in h] for h in rec["controls"]])
        cells[tuple(rec["cell"])] = data.reshape(*(d + 1 for d in rec["degree"]), 4)
    return cells


def panel(ax, cells, extra, zoom):
    extent = []
    for (r, _, k), net in cells.items():
        if k != 0 or (not zoom and r >= 2):
            continue
        inner, outer = (arc(net, s, -1)[:, :2] for s in (0, -1))
        # Radial edges are affine for every sector and all four sides of
        # each core patch are affine despite their non-constant weights.
        xy = np.vstack((inner, outer[::-1]))
        ax.fill(*xy.T, fc=PALETTE[r], ec=INK, lw=0.82, joinstyle="round")
        if r == 0 if zoom else r == 1:
            extent.append(inner if zoom else outer)
    for (r, _, k), net in cells.items():
        if (r, k) == (0, 0):
            ax.plot(*arc(net, 0, -1)[:, :2].T, color="#006c62", lw=2)
    if zoom:
        marks = {
            (int(v), float(Fraction(a[0])), float(Fraction(a[1]))) for v, a, b in extra
        }
        for val, x, y in sorted(marks):
            ax.plot(
                x,
                y,
                "o" if val == 3 else "D",
                color="#a03655" if val == 3 else "#57338d",
                mec="white",
                mew=0.7,
                ms=7,
            )
    a = np.vstack(extent)
    m = np.ptp(a, axis=0).max() * (0.09 if zoom else 0.025)
    ax.set_xlim(a[:, 0].min() - m, a[:, 0].max() + m)
    ax.set_ylim(a[:, 1].min() - m, a[:, 1].max() + m)
    ax.set_aspect("equal")
    ax.axis("off")


def main():
    fig = plt.figure(figsize=(12, 8), facecolor="white")
    fig.text(
        0.055,
        0.933,
        "A blind opening without a collapsed axis",
        fontsize=20,
        color=INK,
        weight="bold",
    )
    fig.text(
        0.055,
        0.885,
        "Left: above the floor, empty cavity.     Right: below the floor, solid material (enlarged).",
        fontsize=12,
        color="#3c5a71",
    )
    for i, rec in enumerate(json.loads((OUT / "checks.json").read_text())[:2]):
        cells = meshes(rec["case"])
        name = ["Circular pocket", "Spline pocket"][i]
        label = f"{name}   /   {rec['sectors']} sectors   /   {len(cells)} curved hexes"
        y = 0.827 - 0.39 * i
        fig.text(0.055, y, label, fontsize=13, weight="bold", color=INK)
        for j in range(2):
            ax = fig.add_axes([0.04 + j * 0.48, y - 0.345, 0.435, 0.317])
            panel(ax, cells, rec["extraordinary"], bool(j))
    items = [
        Patch(facecolor=PALETTE[i], edgecolor=INK, label=label)
        for i, label in enumerate(["Wall layer", "Outer stock", "Inner collar", "Core"])
    ]
    for val, mark, color in [(3, "o", "#a03655"), (6, "D", "#57338d")]:
        items.append(
            Line2D([], [], marker=mark, color=color, lw=0, ms=7, label=f"Valence {val}")
        )
    fig.legend(
        handles=items,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.015),
        ncol=6,
        frameon=False,
    )
    fig.savefig(OUT / "bottoms.png", dpi=150)


if __name__ == "__main__":
    main()
