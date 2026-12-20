"""Draw four saved U2a revisions and check the frozen parent sets."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from local_rim import DARK, LINE, TEAL, BLUE, boundary, curve, spans

SEA = "#a1e2d9"
GOLD = "#ffdb84"
SALMON = "#ffad72"


def verify(folder):
    groups = []
    for key in ("solid", "pocket", "bevel", "fillet"):
        body = json.loads((folder / f"{key}.json").read_bytes())["body"]
        groups.append(body["parents"])
    frozen = {
        p["id"]: p
        for p in groups[0]
        if all(any(v == p for v in group) for group in groups[1:])
    }
    assert len(frozen) == 8 and len(list(spans(frozen.values()))) == 32
    assert [len(list(spans(g))) for g in groups] == [48, 76, 84, 108]
    return groups, frozen


def panel(fig, box):
    ax = fig.add_axes(box)
    ax.set_aspect("equal")
    ax.axis("off")
    return ax


def footprint(ax, group, frozen):
    for key, k, h in spans(group):
        if k:
            continue
        top = boundary(h[:, :, 0])
        bottom_only = np.all(h[:, :, -1, 2] * 2 == h[:, :, -1, 3] * 3)
        color = BLUE if key in frozen else GOLD if bottom_only else SEA
        ax.fill(*top[:, :2].T, fc=color, ec=LINE, lw=1)
        if key in frozen:
            ax.plot(*curve(h[0, :, 0])[:, :2].T, color=TEAL, lw=2.2, zorder=4)
    ax.plot([0, 12], [0, 0], color=DARK, ls=(0, (3, 2)), lw=1.1, zorder=5)
    ax.set(xlim=(-12.3, 12.3), ylim=(-12.3, 12.3))


def section(ax, group, frozen, zoom=False):
    # The upper half of the y=0 join is an entire parametric side on each
    # annulus and collar chart in this example. The floor is shown solid.
    ax.fill([0, 3, 3, 0], [0, 0, 1.5, 1.5], fc=GOLD, ec=LINE, lw=1)
    joins = []
    for key, k, h in spans(group):
        if not (
            np.all(h[:, 0, :, 1] == 0)
            and np.all(h[..., 0] > 0)
            and np.max(h[..., 1]) > 0
        ):
            continue
        face = h[:, 0]
        pts = boundary(face)
        if key in frozen:
            joins.append(curve(face[0]))
        color = BLUE if key in frozen else SALMON if "_rim_" in key else SEA
        ax.fill(*pts[:, [0, 2]].T, fc=color, ec=LINE, lw=1.1)
    assert len(joins) == 4
    for data in joins:
        ax.plot(*data[:, [0, 2]].T, color=TEAL, lw=2.6)
    if zoom:
        ax.set(xlim=(2.54, 7.36), ylim=(5.57, 8.21))
        ax.plot([3, 3, 3.5], [7.5, 8, 8], ls=":", color=LINE, lw=1.15)
        ax.text(
            6.65, 7, "same\nparent", ha="center", va="center", color=LINE, fontsize=11
        )
    else:
        ax.set(xlim=(-0.2, 12.2), ylim=(-0.25, 8.35))
        ax.text(1.48, 4.7, "void", ha="center", color=LINE, fontsize=12)
        ax.text(1.5, 0.57, "floor", ha="center", color=DARK, fontsize=11)
        ax.text(9, 4.82, "unchanged", ha="center", color=LINE, fontsize=11)
        for x, y, u, v in [(3, 1.5, 1.58, 2.52), (6, 2, 9, 2.87)]:
            ax.annotate(
                f"{y:g} mm",
                xy=(x, y),
                xytext=(u, v),
                color=DARK,
                ha="center",
                fontsize=11,
                arrowprops={"arrowstyle": "->", "color": DARK, "lw": 1.2},
            )


def draw(folder):
    groups, frozen = verify(folder)
    fig = plt.figure(figsize=(14, 9.3), dpi=170, facecolor="white")

    def text(x, y, s, size=13, color=DARK, weight="normal", ha="left"):
        fig.text(x, y, s, ha=ha, color=color, fontsize=size, weight=weight)

    text(
        0.04,
        0.941,
        "A blind pocket without a new knot in the outer collar",
        22,
        weight="bold",
    )
    text(
        0.04,
        0.895,
        "24 × 24 × 8 mm plate     /     Ø6 mm opening     /     1.5 mm floor     /     8 original parents and their 32 spans stay intact",
        13,
        LINE,
    )
    for i, (title, summary) in enumerate(
        [
            ("A    Full stock", "12 parents   /   48 hexes"),
            ("B    Pocket", "28 parents   /   76 hexes"),
        ]
    ):
        x = 0.144 + 0.254 * i
        text(x, 0.832, title, 15, weight="bold", ha="center")
        footprint(panel(fig, [x - 0.113, 0.494, 0.226, 0.312]), groups[i], frozen)
        text(x, 0.456, summary, 12, LINE, ha="center")
    text(
        0.744,
        0.832,
        "C    Section at y = 0, right half",
        15,
        weight="bold",
        ha="center",
    )
    section(panel(fig, [0.548, 0.493, 0.395, 0.315]), groups[1], frozen)
    text(
        0.744,
        0.456,
        "The inner layers slope to the original joins.",
        12,
        LINE,
        ha="center",
    )
    for i, (title, n) in enumerate(
        [("D    Chamfer 0.5 × 0.5 mm", 84), ("E    Fillet R0.5 mm", 108)]
    ):
        x = 0.262 + 0.47 * i
        text(x, 0.392, f"{title}    /    {n} hexes", 14, weight="bold", ha="center")
        section(
            panel(fig, [x - 0.202, 0.092, 0.404, 0.284]), groups[2 + i], frozen, True
        )
    text(
        0.5,
        0.042,
        "Teal: protected joins.    Orange: the local rim edit.    A–B: base footprints.    C: floor partitions omitted.    D–E: enlarged rim.",
        12,
        TEAL,
        ha="center",
    )
    fig.savefig(folder / "local-cavity.png")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    draw(parser.parse_args().folder)
