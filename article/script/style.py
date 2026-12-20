"""Shared page-scale drawing conventions. Axes are positioned in figure fractions."""

import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ARTICLE = Path(__file__).resolve().parents[1]
ROOT = ARTICLE.parent
RESULTS = ROOT / "docs/results"
FIGURE = ARTICLE / "Figure"
EXPERIMENTS = ROOT / "scripts/experiments"
# Use the numerical readers in this checkout, not installed solver packages.
sys.path[:0] = [
    str(p)
    for p in (
        EXPERIMENTS / "recipe_hex",
        EXPERIMENTS / "recipe_field",
        EXPERIMENTS,
        ROOT,
    )
]
INK, SLATE, LINE = "#16344a", "#47677f", "#c4d6e0"
SEA, BLUE, GOLD, RED, LILAC = "#007b71", "#2966a2", "#d67a11", "#c6354f", "#7651a5"
MINT, ICE, SAND, PALE = "#a0e3d3", "#dcebfa", "#ffe4b2", "#eff5f8"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.6,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.titlesize": 9,
        "axes.titleweight": "bold",
        "axes.titlecolor": INK,
        "axes.edgecolor": LINE,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.axisbelow": True,
        "grid.color": LINE,
        "grid.linewidth": 0.45,
        "xtick.color": SLATE,
        "ytick.color": SLATE,
        "xtick.labelsize": 7.7,
        "ytick.labelsize": 7.7,
        "legend.frameon": False,
        "legend.fontsize": 8,
        "lines.solid_capstyle": "round",
        "pdf.fonttype": 42,
    }
)


def data(path):
    return json.loads((RESULTS / path).read_text())


def sheet(height):
    return plt.figure(figsize=(7.1, height), facecolor="white")


def panel(fig, x, y, letter, title):
    fig.text(x, y, letter, color=SEA, size=9.6, weight="bold", va="center")
    fig.text(x + 0.034, y, title, size=9.6, weight="bold", va="center")


def key(fig, labels, y=0.04, x=0.5, cols=None):
    samples = [
        Patch(fc=c) if v != "line" else Line2D([], [], lw=2, color=c)
        for _, c, *args in labels
        for v in [args[0] if args else "fill"]
    ]
    return fig.legend(
        samples,
        [t for t, *_ in labels],
        loc="center",
        bbox_to_anchor=(x, y),
        ncol=cols or len(labels),
        handlelength=1.1,
        handletextpad=0.45,
        columnspacing=1.3,
        borderaxespad=0,
    )


def save(fig, name):
    FIGURE.mkdir(exist_ok=True)
    target = FIGURE / f"{name}.pdf"
    fig.savefig(
        target,
        dpi=320,
        metadata={"CreationDate": None, "Title": name.replace("-", " ")},
    )
    plt.close(fig)
    print(target.name, flush=True)
