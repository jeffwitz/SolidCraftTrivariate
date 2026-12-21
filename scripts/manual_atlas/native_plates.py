"""Render the article's plates and inspect the two real C5 rim sections.

Optional regeneration only. Run from the checkout with PYTHONPATH as in
docs/rtd/reference/illustration-workflow.rst. The Sphinx build consumes the committed PNGs.
"""

import json
from dataclasses import replace
from itertools import product
from pathlib import Path
import subprocess
from zipfile import ZipFile

import matplotlib.pyplot as plt
import numpy as np
from cross_archive import FIXTURE
from cross_native import definition
from crossing import side
from layout import sections
from rim import meridians
from src.exact.bernstein import Q, value

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/rtd/reference/images"
INK, GREY, GREEN, RUST = "#143633", "#4b6575", "#007660", "#a94622"


def article():
    folder = ROOT / "article/Figure"
    for i, name in enumerate(
        ("solid", "sketch", "sections", "turns", "edges", "thb", "walls", "comparison"),
        1,
    ):
        page = folder / f"{i:02}-{name}.pdf"
        subprocess.run(
            [
                "pdftoppm",
                "-singlefile",
                "-png",
                "-scale-to",
                "1800",
                page,
                OUT / f"c5-{name}",
            ],
            check=True,
        )


def stations(stock, layout):
    a, _, ys, zs = layout
    x, _, y, _, h = stock.bounds
    ticks = set()
    for block in side(stock, 0, a, ys, zs):
        if block.key[0] != "rim-x":
            continue
        for index in product((0, -1), repeat=3):
            u, v, w, q = block.net[index]
            if u / q == x + stock.radius and w / q == h:
                ticks.add(v / q - y)
    return np.array(sorted(ticks), float)


def meridian(ax, before, after):
    ax.set_aspect("equal")
    ax.set_xlim(-0.09, 2.31)
    ax.set_ylim(-2.31, 0.09)
    ax.axis("off")
    ax.plot([0, 2.19], [0, -2.19], ":", lw=1, c=GREY, zorder=3)
    for i, (c, s) in enumerate([(GREY, before), (GREEN, after)]):
        r = float(s.radius)
        tiles = list(meridians(s.radius, s.depth, before.radius))
        for p in tiles:
            edges = (p[0], p[:, -1], p[-1, ::-1], p[::-1, 0])
            q = np.array(
                [value(row, Q(j, 48)) for row in edges for j in range(49)], float
            )
            u, v = (q[:, :2] / q[:, 2:]).T
            ax.fill(
                r - u, v - r, fc=["#f1f5f7", "#caece3"][i], ec=c, zorder=1 + i, lw=1.5
            )
        x, y, w = tiles[-1][-1, -1]
        ax.scatter([r], [-r], s=52, color=c, zorder=6)
        ax.scatter(
            [r - float(x / w)], [float(y / w) - r], s=30, color=c, marker="s", zorder=6
        )
        if i:
            ax.annotate(
                f"Centre R{r:g}",
                xy=(r, -r),
                xytext=(0.64, 0.085),
                va="top",
                fontsize=11,
                color=c,
                arrowprops=dict(arrowstyle="-", color=c, shrinkB=6, relpos=(0.05, 0.0)),
            )
        else:
            ax.text(
                r - 0.04, -r - 0.16, f"Centre R{r:g}", fontsize=11, color=c, ha="right"
            )
    ax.annotate(
        "",
        xy=(0.54, -0.54),
        xytext=(1.95, -1.95),
        arrowprops=dict(arrowstyle="-|>", lw=1.7, color=INK, mutation_scale=12),
        zorder=5,
    )


def lengths(ax, base, after):
    fixed = base.copy()
    fixed[[0, -1]] = after[[0, -1]]
    ax.set_xlim(-0.3, 48.3)
    ax.set_ylim(-0.5, 3.15)
    ax.axis("off")
    rows = [
        (base, GREY, "R2   /   Original"),
        (fixed, RUST, "R0.51   /   Interior cuts fixed"),
        (after, GREEN, "R0.51   /   Redistributed"),
    ]
    for i, (data, c, desc) in enumerate(rows):
        yy = 2.44 - i * 1.22
        for j, (start, end) in enumerate(zip(data, data[1:])):
            ax.fill_between(
                [start, end],
                yy - 0.105,
                yy + 0.105,
                facecolor=c,
                alpha=1 if not j else (0.22 if j % 2 else 0.10),
            )
        ax.vlines(data, yy - 0.117, yy + 0.117, lw=1.5, color=c)
        ax.text(0, yy + 0.325, desc, fontsize=12, color=c, weight="bold")
        ax.text(
            48,
            yy + 0.325,
            f"{data[1] - data[0]:.2f} mm",
            ha="right",
            fontsize=12,
            color=c,
            weight="bold",
        )
        if i < 2:
            for z, z2 in zip(data, rows[i + 1][0], strict=True):
                ax.plot(
                    [z, z2], [yy - 0.14, yy - 1.08], color="#9aadb5", lw=0.8, ls="--"
                )


def transport():
    with ZipFile(FIXTURE) as archive:
        stock = definition(json.loads(archive.read("feature.json")))[1]
    layout = next(sections(stock))
    smaller = replace(stock, radius=Q(51, 100), guide=stock.radius)
    base, after = (stations(s, layout) for s in (stock, smaller))
    assert len(base) == len(after) == 13
    np.testing.assert_allclose(
        np.diff(base) / np.ptp(base), np.diff(after) / np.ptp(after)
    )
    fig = plt.figure(figsize=(12, 5.6), dpi=150)
    fig.text(
        0.045, 0.91, "1    Across the round", fontsize=16, color=INK, weight="bold"
    )
    fig.text(
        0.446,
        0.91,
        "2    Along the contact line",
        fontsize=16,
        color=INK,
        weight="bold",
    )
    meridian(fig.add_axes([0.035, 0.195, 0.345, 0.64]), stock, smaller)
    lengths(fig.add_axes([0.445, 0.19, 0.52, 0.67]), base, after)
    fig.text(
        0.045,
        0.06,
        "Centre (●) and junction (■) move\nalong the same 45° line.",
        fontsize=12,
        color=GREY,
    )
    fig.text(
        0.446,
        0.06,
        "Twelve intervals share the extra length.\nThe first interval is shown in solid colour.",
        fontsize=12,
        color=GREY,
    )
    fig.savefig(OUT / "round-transport.png")


if __name__ == "__main__":
    article()
    transport()
