"""Figures 2–5. Geometry comes from the source sketches, layout and exact nets.

Only plotting coordinates are sampled. These drawings do not certify a mesh.
"""

from fractions import Fraction
import json
import numpy as np
from matplotlib.patches import Polygon, Rectangle
from style import (
    RESULTS,
    INK,
    SLATE,
    SEA,
    BLUE,
    LILAC,
    GOLD,
    RED,
    MINT,
    ICE,
    SAND,
    PALE,
    sheet,
    panel,
    key,
    save,
)
from layout import Sweep, sections
from maps import bern
from profiles import read
from rim import meridians
from view import arc


def curve(points):
    return bern(len(points) - 1)(np.linspace(0, 1, 81)) @ points.astype(float)


def drawing(fig, box):
    ax = fig.add_axes(box, aspect="equal")
    ax.axis("off")
    return ax


def sketch(s, sweeps):
    fig = sheet(3.88)
    panel(fig, 0.012, 0.947, "A", "Original cubics on a common x axis")
    panel(fig, 0.61, 0.947, "B", "Material at x = 5 mm")
    x0, x1, y0, y1, h = map(float, s.bounds)
    section_x = 5.0
    ordinates = []
    for i, (loop, color, label) in enumerate(zip(s.curves, (SEA, BLUE), ("y", "z"))):
        ax = fig.add_axes([0.09, 0.563 - 0.384 * i, 0.453, 0.301])
        ax.set_xlim(-16, 36)
        ax.set_ylim([(-8, 12), (21, 41)][i])
        ax.set_ylabel(label + " (mm)")
        ax.set_xticks(np.arange(-10, 36, 10))
        ax.tick_params(labelbottom=bool(i))
        if i:
            ax.set_xlabel("x (mm)", labelpad=1)
        for sw, col in zip(sweeps, (SEA, BLUE)):
            for end in sw.ends.values():
                ax.axvspan(*map(float, end.bounds()), color=col, alpha=0.12, lw=0)
        ax.axvline(section_x, color=RED, ls="--", lw=1.1)
        for _, pts in loop:
            ax.plot(*pts.astype(float).T, lw=0.85, c=SLATE, ls=":", marker=".", ms=3)
            ax.plot(*curve(pts).T, lw=1.65, color=color)
            ax.scatter(
                *pts[0].astype(float), c=color, edgecolor="white", s=28, zorder=4
            )
        ax.grid(axis="y", alpha=0.45)
        # Read the opposing wall coordinates from a regular interval, not a silhouette.
        t = sweeps[i].profile.graphs(4, 6)
        ordinates.append(
            [bern(len(g.heights) - 1)(0.5) @ g.heights.astype(float) for g in t]
        )
    ax = drawing(fig, [0.61, 0.178, 0.377, 0.69])
    a, b = ordinates[0]
    c, d = ordinates[1]
    f = float(s.floor)
    ax.add_patch(Rectangle((y0, 0), y1 - y0, h, facecolor=PALE, ec=INK, lw=1.05))
    ax.add_patch(Rectangle((a, 0), b - a, h, fc=MINT, alpha=0.82))
    ax.add_patch(Rectangle((y0, c), f - y0, d - c, fc="#95bee9", alpha=0.8))
    ax.add_patch(
        Rectangle((a, c), b - a, d - c, fc="#e7e1fb", hatch="////", ec=LILAC, lw=0)
    )
    for y in (a, b):
        ax.plot([y, y, np.nan, y, y], [0, c, np.nan, d, h], color=SEA, lw=2)
    for z in (c, d):
        ax.plot([y0, a, np.nan, b, f], [z, z, np.nan, z, z], color=BLUE, lw=2)
        ax.scatter([a, b], [z, z], s=22, color=RED, zorder=6, edgecolor="white", lw=0.6)
    ax.plot([f, f], [c, d], c=GOLD, lw=2)
    ax.text(
        (a + b) / 2,
        c / 2,
        "Z cut",
        ha="center",
        color=SEA,
        rotation=90,
        va="center",
        weight="bold",
    )
    ax.text(
        (y0 + a) / 2,
        (c + d) / 2,
        "Y cut",
        ha="center",
        color=BLUE,
        va="center",
        weight="bold",
    )
    ax.text(y0 + 2, 5, "stock", color=SLATE)
    ax.annotate(
        "floor",
        (f, (c + d) / 2),
        (y1 - 7, 15),
        ha="center",
        arrowprops=dict(arrowstyle="->", color=GOLD),
    )
    ax.text(a - 1, h + 1.5, "z", ha="right", color=SLATE, style="italic")
    ax.text(y1 + 2, 0, "y", ha="center", color=SLATE, style="italic")
    ax.set(xlim=(y0 - 1, y1 + 4), ylim=(-2, h + 6))
    key(
        fig,
        [("Through", SEA), ("Blind", BLUE), ("Overlap", LILAC), ("Seam", RED)],
        x=0.793,
        y=0.115,
        cols=2,
    )
    save(fig, "02-sketch")


def cases():
    fig = sheet(2.42)
    labels = ["Open, 9 sectors", "Blind, 12 sectors", "Below floor (detail)"]
    palette = [MINT, ICE, SAND, "#f2ac55"]
    for i, title in enumerate(labels):
        panel(fig, 0.008 + 0.333 * i, 0.909, "ABC"[i], title)
        ax = drawing(fig, [0.004 + 0.333 * i, 0.172, 0.321, 0.642])
        path = "recipe-pocket/spline.jsonl" if i else "recipe-annulus/through.jsonl"
        for rec in map(json.loads, (RESULTS / path).read_text().splitlines()):
            layer, _, k = rec["cell"]
            if k or (i != 2 and layer >= 2) or (i == 2 and layer < 2):
                continue
            points = [[float(Fraction(v)) for v in h] for h in rec["controls"]]
            net = np.array(points).reshape(*(d + 1 for d in rec["degree"]), 4)
            p, q = (arc(net, r, 0)[:, :2] for r in (0, -1))
            ax.fill(*np.vstack((p, q[::-1])).T, fc=palette[layer], ec=INK, lw=0.6)
            if layer in (0, 2):
                ax.plot(*(p if layer == 0 else q).T, color=SEA, lw=1.35)
            if layer == 3:
                ax.scatter(*p[0], s=24, c=LILAC, ec="white", lw=0.6, zorder=3)
        ax.margins(0.02)
    key(
        fig,
        [
            ("Wall strip", MINT),
            ("Outer strip", ICE),
            ("Collar", SAND),
            ("Core", palette[-1]),
            ("Valence six", LILAC),
        ],
        y=0.085,
    )
    save(fig, "03-sections")


def tile(ax, t, dx=0):
    a, b = (curve(t.p[:, j, :]) for j in (0, -1))
    a[:, 0] += dx
    b[:, 0] += dx
    fill = {"band": ICE, "turn": MINT, "plug": SAND}.get(t.zone, PALE)
    ax.fill(*np.vstack((a, b[::-1])).T, fc=fill, ec=INK, lw=0.67)
    if t.edge:
        ax.plot(*[a, b][t.edge[-1]].T, c=SEA, lw=1.6)


def fans(s, sweeps):
    fig = sheet(3.05)
    slabs = list(sections(s))
    for i, title in enumerate(["Through turn", "Blind turn", "Behind the floor"]):
        panel(fig, 0.013 + 0.33 * i, 0.924, "ABC"[i], title)
        ax = drawing(fig, [0.008 + 0.33 * i, 0.175, 0.315, 0.661])
        axis = int(i > 0)
        turn = sweeps[axis].ends[-1]
        x = float(turn.far)
        y = float((turn.low + turn.high) / 2)
        for left, right, *pair in slabs:
            if float(right) < x or float(left) > x + 7:
                continue
            for t in pair[axis]:
                if i == 2 or t.zone != "plug":
                    tile(ax, t, -x)
        ax.set_xlim(-0.12, 6.85)
        ax.set_ylim(y - 3.66, y + 3.66)
        ax.axvline(float(turn.cut) - x, color=RED, lw=1.1, ls=(0, (2, 2)))
        if i < 2:
            ax.text(4.23, y, "void", ha="center", va="center", color=SLATE)
    key(
        fig,
        [
            ("Fan", MINT),
            ("Wall strip", ICE),
            ("Plug", SAND),
            ("Slab boundary", RED, "line"),
        ],
        y=0.078,
    )
    save(fig, "04-turns")


def edges(s):
    fig = sheet(2.96)
    panel(fig, 0.012, 0.934, "A", "Round: meridian")
    panel(fig, 0.348, 0.934, "B", "Miter in plan")
    panel(fig, 0.679, 0.934, "C", "Bevel: local cut")
    ax = drawing(fig, [0.018, 0.192, 0.295, 0.62])
    r, d = float(s.radius), float(s.depth)
    for i, net in enumerate(meridians(s.radius, s.depth)):
        curves = []
        for h in net:
            p = curve(h)
            curves.append(p[:, :2] / p[:, 2:])
        ax.fill(
            *np.vstack((curves[0], curves[1][::-1])).T,
            fc=[ICE, "#d7ccef", MINT][i],
            ec=INK,
            lw=1,
        )
        if i < 2:
            ax.plot(*curves[1].T, c=LILAC, lw=2.2)
    ax.scatter(0.4 * r, 0.4 * r, s=24, color=RED, zorder=5, ec="white", lw=0.5)
    ax.text(0.02 * r, 1.055 * r, "top", color=SLATE)
    ax.text(1.055 * r, 0.02 * r, "side", color=SLATE, rotation=90)
    ax.text((r - d) / 2, -0.13 * r, "R − D", ha="center")
    ax.set(xlim=(-0.12 * r, 1.17 * r), ylim=(-0.2 * r, 1.17 * r))
    ax = drawing(fig, [0.35, 0.192, 0.29, 0.62])
    for flip in (False, True):
        for j, (a, b) in enumerate(zip((0, r - d), (r - d, r))):
            poly = np.array([[-r, a], [a, a], [b, b], [-r, b]])
            if flip:
                poly = poly[:, ::-1]
            ax.fill(*poly.T, fc=[ICE, "#d7ccef"][int(flip)], ec=INK, lw=0.9)
    ax.add_patch(Rectangle((-r, -r), r, r, fc=MINT, ec=INK))
    ax.text(-0.5 * r, -0.5 * r, "core", ha="center", va="center")
    ax.plot([0, r], [0, r], lw=1.8, color=RED)
    ax.text(-0.49 * r, 0.31 * r, "strip 1", ha="center", color=BLUE)
    ax.text(0.45 * r, -0.48 * r, "strip 2", ha="center", color=LILAC)
    ax.set(xlim=(-r * 1.04, r * 1.04), ylim=(-r * 1.04, r * 1.04))
    ax = drawing(fig, [0.673, 0.168, 0.313, 0.66])
    ax.add_patch(
        Polygon(
            [(0, d), (0, 2.1 * d), (2.2 * d, 2.1 * d), (2.2 * d, 0), (d, 0)],
            fc=ICE,
            ec=INK,
        )
    )
    ax.add_patch(Polygon([(0, 0), (d, 0), (0, d)], fc=SAND, ec=GOLD, lw=0.7, ls="--"))
    ax.plot([0, d], [d, 0], c=GOLD, lw=2.2)
    ax.text(1.6 * d, -0.12 * d, "front", ha="center", va="bottom")
    ax.text(-0.12 * d, 1.62 * d, "wall", ha="right", rotation=90, va="center")
    ax.text(1.28 * d, 1.25 * d, "material", ha="center", color=BLUE)
    ax.text(0.46 * d, -0.11 * d, "D", va="bottom", color=GOLD)
    ax.text(-0.1 * d, 0.48 * d, "D", ha="right", color=GOLD)
    ax.set(xlim=(-0.45 * d, 2.38 * d), ylim=(2.24 * d, -0.5 * d))
    key(
        fig,
        [
            ("Exact arc", LILAC, "line"),
            ("Interior junction / miter", RED),
            ("Removed wedge", SAND),
        ],
        y=0.067,
    )
    save(fig, "05-edges")


if __name__ == "__main__":
    stock = read(RESULTS / "opening-bevel-fit/inputs.zip")
    planes = [Sweep(stock, i) for i in range(2)]
    sketch(stock, planes)
    cases()
    fans(stock, planes)
    edges(stock)
