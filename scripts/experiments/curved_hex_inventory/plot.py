"""Orthographic projections of parametric centres, not cell outlines or stress."""

from collections import Counter
from pathlib import Path
import json
import sys
import matplotlib.pyplot as plt
import numpy as np


def draw(ledger, output):
    rows = list(map(json.loads, (ledger / "cells.jsonl").read_text().splitlines()))
    plans = [row["proofs"]["50"] for row in rows]
    tags = np.array([p.get("reason", p["action"]) for p in plans])
    count = Counter(tags)
    x = np.array([row["diagnostic"]["center_mm"] for row in rows])
    pairs = [("keep", "split"), ("angle", "budget"), ("singular", "unknown")]
    labels = dict(
        keep="Unchanged",
        split="Subdivide",
        angle="Angle obstruction",
        budget="Budget obstruction",
        singular="Nonregular",
        unknown="Indeterminate",
    )
    colors = ["#19705b", "#3164be", "#b51848", "#d87500", "#6137a2", "#036787"]
    fig, axes = plt.subplots(2, 3, figsize=(14, 7.7))
    for col, pair in enumerate(pairs):
        for row, k in enumerate([1, 2]):
            ax = axes[row, col]
            ax.scatter(x[:, 0], x[:, k], color="#e4e9ef", s=9, edgecolors="none")
            for i, tag in enumerate(pair):
                y = x[tags == tag]
                ax.scatter(
                    y[:, 0],
                    y[:, k],
                    color=colors[2 * col + i],
                    marker=["o", "^"][i],
                    s=[16, 24][i],
                    linewidths=0.25,
                    edgecolors="white",
                    alpha=0.86,
                    label=f"{labels[tag]}  {count[tag]}",
                )
            ax.set_aspect("equal", adjustable="datalim")
            ax.set_ylabel("YZ"[row] + " (mm)")
            if row == 1:
                ax.set_xlabel("X (mm)")
            else:
                ax.legend(
                    loc="lower center",
                    bbox_to_anchor=(0.5, 1.04),
                    ncols=2,
                    frameon=False,
                    fontsize=9,
                    handletextpad=0.1,
                    columnspacing=0.8,
                )
            ax.spines[["right", "top"]].set_visible(False)
            ax.tick_params(colors="#405570", labelsize=9)
    fig.text(
        0.055,
        0.949,
        "Curved hex inventory   /   two spline cuts, fillet and entry bevel",
        fontsize=18,
        weight="bold",
        color="#123458",
    )
    fig.text(
        0.055,
        0.90,
        "Local condition target 50   •   parametric centres projected through the full body   •   points may overlap   •   not a stress map",
        fontsize=12,
        color="#405570",
    )
    fig.subplots_adjust(
        left=0.06, right=0.98, top=0.81, bottom=0.08, wspace=0.24, hspace=0.22
    )
    fig.savefig(output, dpi=160)


if __name__ == "__main__":
    draw(Path(sys.argv[1]), sys.argv[2])
