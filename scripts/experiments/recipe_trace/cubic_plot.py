"""Display both FEM differences and the full frozen verdict, without smoothing."""

import json
from pathlib import Path
import sys
import numpy as np
from axial_plot import (
    plt,
    INK,
    GRAY,
    TEAL,
    PALE,
    AMBER,
    text,
    box,
    GROUPS,
    LABELS,
)


KEYS = ("H0", "H1", "Hc", "Hs", "A0", "A1", "Ac", "As")
COLORS = {
    "pass": (TEAL, "#d7f0eb"),
    "fail": (AMBER, "#fde9de"),
    "unresolved": (GRAY, PALE),
}


def comparison(root, report, panel):
    fig = plt.figure(figsize=(16.6, 7.6), facecolor="white")
    subtitle = "New sites" if panel == "fresh" else "Original sites"
    text(
        fig,
        0.026,
        0.938,
        "Blind floor    /    Stress tensor difference to graded FEM N1  (%)",
        22,
        "bold",
    )
    text(
        fig,
        0.027,
        0.864,
        subtitle
        + "      H   all hexes       A   16 prisms at the turns                0   quadratic C⁰       1   quadratic C¹       c   cubic C⁰       s   cubic C¹",
        13,
        color=GRAY,
    )
    box(fig, 0.026, 0.82, 0.948, 0.003, INK)
    for i, label in enumerate(LABELS):
        y = 0.629 - i * 0.056
        text(fig, 0.026, y, label, 11, "bold" if i < 2 else "normal")
        text(
            fig,
            0.142,
            y,
            str(report["P"][panel][GROUPS[i]]["n"]),
            10,
            "normal",
            GRAY,
            "right",
        )
    text(fig, 0.026, 0.69, "Region", 12, "bold")
    text(fig, 0.142, 0.69, "n", 11, "bold", GRAY, "right")
    for j, (load, title) in enumerate(
        (("P", "Pressure"), ("U", "Prescribed displacement"))
    ):
        left = 0.156 + j * 0.417
        text(fig, left, 0.756, load + "   /   " + title, 15, "bold")
        for k, name in enumerate(("FEM", *KEYS)):
            x = left + k * 0.044
            text(fig, x + 0.0215, 0.69, name, 11, "bold", INK, "center")
            for i, key in enumerate(GROUPS):
                y = 0.629 - i * 0.056
                row = report[load][panel][key]
                if k:
                    r = row["results"][name]
                    v = r["N1"]["tensor"]
                    fg, bg = COLORS[r["Ngate"]]
                else:
                    v = row["spread"]["N"]["tensor"]
                    fg, bg = INK, "#dbe8f6"
                box(fig, x, y - 0.025, 0.0425, 0.05, bg)
                text(
                    fig,
                    x + 0.0215,
                    y,
                    "%.2f" % (100 * v),
                    11,
                    "bold" if name.endswith("s") or not k else "normal",
                    fg,
                    "center",
                )
    box(fig, 0.026, 0.179, 0.948, 0.002, INK)
    text(
        fig,
        0.027,
        0.13,
        "FEM: N0–N1 spread.   Grey: spread > 5%.   Green: both local checks pass.   Orange: at least one check fails.",
        12,
        "bold",
    )
    text(
        fig,
        0.027,
        0.064,
        "Checks: tensor and von Mises each ≤ 10%, neither > 2 percentage points worse than its own 0.    C¹ applies at three layer joins only.",
        12,
        color=GRAY,
    )
    fig.savefig(root / (panel + ".png"), dpi=160)
    plt.close(fig)


def contrast(root, report):
    fig = plt.figure(figsize=(14, 7.5), facecolor="white")
    text(
        fig,
        0.04,
        0.935,
        "Inside the plug   /   Axial degree and continuity",
        22,
        "bold",
    )
    text(
        fig,
        0.04,
        0.865,
        "New sites   •   624 points in the central band per load.     Bars: tensor difference to N1 (%)     Circles: same comparison to N0.",
        12,
        color=GRAY,
    )
    box(fig, 0.04, 0.82, 0.92, 0.003, INK)
    positions = np.array([9.0, 8.0, 6.5, 5.5, 4.0, 3.0, 1.5, 0.5])
    order = ("H0", "A0", "H1", "A1", "Hc", "Ac", "Hs", "As")
    shades = {"0": "#6987a8", "1": "#b86331", "c": "#60885f", "s": TEAL}
    for j, (load, title) in enumerate(
        (("P", "Pressure"), ("U", "Prescribed displacement"))
    ):
        left = 0.182 + 0.407 * j
        ax = fig.add_axes((left, 0.205, 0.36, 0.53))
        text(fig, left, 0.766, load + "   /   " + title, 15, "bold")
        for code, y in zip(order, positions):
            row = report[load]["fresh"]["band-layers"]["results"][code]
            val = row["N1"]["tensor"] * 100
            ax.barh(y, val, height=0.7, color=shades[code[1]], zorder=2)
            ax.plot(
                row["N0"]["tensor"] * 100,
                y,
                "o",
                color="white",
                markeredgecolor=INK,
                markersize=7,
                zorder=3,
            )
            ax.text(
                val + 0.32,
                y,
                f"{val:.2f}",
                ha="left",
                va="center",
                color=INK,
                fontsize=11,
                weight="bold",
            )
        ax.set(
            yticks=positions,
            yticklabels=order,
            xlim=(0, 8),
            ylim=(-0.14, 9.65),
            xticks=np.arange(0, 9, 2),
        )
        ax.tick_params(length=0, pad=8, colors=INK, labelsize=11)
        ax.spines[:].set_visible(False)
        ax.grid(axis="x", color="#dfe6ed")
        for y in (2.25, 4.75, 7.25):
            ax.axhline(y, color=PALE)
        if not j:
            for label, y in zip(
                ("Quadratic C⁰", "Quadratic C¹", "Cubic C⁰", "Cubic C¹"),
                positions[::2] - 0.5,
            ):
                text(fig, 0.04, 0.205 + 0.53 * (y + 0.14) / 9.79, label, 12, "bold")
    text(
        fig,
        0.04,
        0.095,
        "H: all hexes.    A: 16 prisms at the turns.    C¹ changes the three axial joins only.    All other mechanical traces remain C⁰.",
        11,
        color=GRAY,
    )
    text(
        fig,
        0.04,
        0.043,
        "Comparisons are to two discrete FEM fields, not bounds on the exact solution.    See the full table for the lip and wall.",
        11,
        color=GRAY,
    )
    fig.savefig(root / "layers.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    results = json.loads((root / "scores.json").read_text())
    for panel in ("old", "fresh"):
        comparison(root, results, panel)
    contrast(root, results)
