"""Draw exact floor panel edges and the two stiffness diagnostics."""

import json
from pathlib import Path
import sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from maps import bern
from profiles import read
from cross_archive import FIXTURE
from floor_quality import candidate
from floor_partition import Floor


def poly(panel):
    return np.concatenate(
        [bern(len(c) - 1)(np.linspace(0, 1, 65)) @ c.astype(float) for c in panel.edges]
    )


def render(folder):
    f = Floor(read(FIXTURE))
    info = json.loads((folder / "C5.json").read_text())["tests"]
    ink = "#123950"
    muted = "#416881"
    plt.rcParams.update({"text.color": ink, "font.size": 10})
    fig = plt.figure(figsize=(13, 9.3))
    fig.text(
        0.032,
        0.952,
        "Blind pocket   /   Closing the spline cut with curved prisms",
        size=19,
        weight="bold",
    )
    fig.text(
        0.032,
        0.913,
        "C5    •    Actual floor, viewed along the blind cut    •    Blue: quadrilateral   /   Gold: triangle    •    Same outer curve and four axial layers",
        color=muted,
        size=11,
    )
    for x, label in [
        (0.031, "Layout"),
        (0.195, "Floor section"),
        (0.615, "Right turn"),
        (0.757, "Cells"),
        (0.817, "κ₂(J)"),
        (0.873, "κ(K)"),
        (0.935, "κ(DKD)"),
    ]:
        fig.text(x, 0.868, label, weight="bold")
    for i, (tag, label) in enumerate(
        [
            ("H", "Original hexes"),
            ("A", "Retain lanes"),
            ("E", "Four equal"),
            ("C", "Three equal"),
            ("B", "Two equal"),
        ]
    ):
        panels, res = candidate(f, tag)
        row = info[tag]
        y = 0.78 - 0.157 * i
        fig.text(0.031, y + 0.03, tag, weight="bold", size=14, color="#007768")
        fig.text(0.031, y, label, weight="bold", size=10)
        fig.text(0.031, y - 0.027, f"{row['prisms']} prisms", color=muted)
        turn = np.vstack([poly(p) for p in panels if p.turn])
        right = turn[turn[:, 0] > turn[:, 0].mean()]
        for zoom in (False, True):
            ax = fig.add_axes(
                [0.587 if zoom else 0.154, y - 0.069, 0.151 if zoom else 0.42, 0.138]
            )
            for p in panels:
                ax.fill(
                    *poly(p).T,
                    facecolor="#ffc25e" if p.tri else "#c6e2f2",
                    edgecolor=ink,
                    lw=0.94 if zoom else 0.62,
                )
            if zoom:
                lo, hi = right.min(0), right.max(0)
                w = hi[1] - lo[1]
                ax.set_xlim(hi[0] - 0.9 * w, hi[0] + 0.06 * w)
                ax.set_ylim(lo[1] - 0.05 * w, hi[1] + 0.05 * w)
            ax.set_aspect("equal")
            ax.axis("off")
        raw, scaled = [row["orders"][-1][k]["condition"] for k in ("raw", "scaled")]
        for x, strval in zip(
            [0.774, 0.835, 0.889, 0.958],
            [
                str(row["hexes"] + row["prisms"]),
                f"{res['whole']['sample']:.2f}",
                f"{raw:,.0f}",
                f"{scaled:.1f}",
            ],
        ):
            fig.text(
                x,
                y,
                strval,
                ha="center",
                color=ink,
                weight="bold" if tag == "A" else "normal",
                size=11,
            )
    fig.text(
        0.031,
        0.035,
        "κ₂(J): sampled maximum, equilateral prism reference.   K: isolated rear fill, fixed mantle.   D = diag(K)⁻¹ᐟ².   Counts exclude the retained solid.",
        color=muted,
    )
    fig.savefig(folder / "floor.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    render(Path(sys.argv[1]))
