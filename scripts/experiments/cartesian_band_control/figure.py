"""Illustrate the two matched support footprints and all four line metrics."""

import json
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from carriers import Cartesian
from material_intervals import inputs


def picture():
    d, _ = inputs()
    fig = plt.figure(figsize=(11, 6), layout="constrained")
    grid = fig.add_gridspec(1, 3, width_ratios=[1, 1, 2.4])
    colors = ["#667687", "#c2551d", "#167669"]
    axes = [fig.add_subplot(grid[i]) for i in range(3)]
    for ax, clear in zip(axes[:2], (False, True), strict=True):
        b = Cartesian(d, clear)
        u = np.linspace(0, 1, 321)
        for a, r in [
            (u, np.full_like(u, k)) for k in np.unique(b.r.t) if k <= b.end
        ] + [(np.full_like(u, k), u * b.end) for k in np.unique(b.u.t)]:
            ax.plot(*b.plane(a, r, geom=True)[0].T, color=colors[2], lw=0.75)
        for lattice in b.halves:
            ax.scatter(*(lattice.centres * lattice.pitch).T, s=8, c=colors[1])
        ax.set(
            aspect="equal",
            title="Right band" if clear else "Left band",
            xlabel="X (mm)",
        )
    axes[0].set_ylabel("Z (mm)")
    ax = axes[2]
    scores = json.loads(Path("comparison.json").read_text())["solves"]
    for k, (tag, name) in enumerate(
        [("bulk", "THB alone"), ("cart", "THB + Cartesian"), ("offset", "THB + offset")]
    ):
        y = np.arange(4) + (k - 1) * 0.24
        vals = [100 * row["vm"] for row in scores[tag + "Yq9"]["profiles"]]
        bars = ax.barh(y, vals, 0.205, color=colors[k], label=name)
        ax.bar_label(bars, fmt="%.3f", padding=3, fontsize=9)
    ax.set_yticks(range(4), ["A  0.5 mm", "A  1 mm", "B  0.5 mm", "B  1 mm"])
    ax.invert_yaxis()
    ax.set_xlabel("Relative von Mises line error vs FEM (%)")
    ax.set_title("Native U · q9")
    ax.margins(x=0.2)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=3, fontsize=8)
    fig.suptitle("Same enrichment regions and 88,307 free DOFs in both enriched spaces")
    fig.savefig("matched.png", dpi=155)


if __name__ == "__main__":
    picture()
