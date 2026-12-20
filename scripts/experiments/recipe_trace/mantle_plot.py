"""Draw the actual lip neighbourhood and both independent reference readings."""

import json
from pathlib import Path
import sys
import numpy as np
from matplotlib.patches import Rectangle
from axial_plot import plt, INK, GRAY, PALE, TEAL, AMBER, text, box, GROUPS, LABELS
from cubic_plot import COLORS


BLUE = "#2867aa"
TURQ = "#56c4b4"
GOLD = "#ffbb71"
LILAC = "#aba6de"


def footprint(ax):
    from axial import Body
    from domain import reference
    from mantle import index, plane
    from maps import geometry

    body = Body("A")
    m = body.m
    _, cells, _ids, _counts = index(body)
    y = plane(body)

    def poly(c, ids):
        corners = reference(c.prism)[0][ids]
        a = np.linspace(0, 1, 25)[None, :, None]
        r = (1 - a) * corners[:, None] + a * np.roll(corners, -1, axis=0)[:, None]
        x = geometry(c.net.astype(float), r.reshape(-1, 3))[0]
        np.testing.assert_allclose(x[:, 1], float(y), atol=1.0e-10, rtol=0)
        return x[:, [0, 2]].T

    for c in m.cells:
        if "floor" in c.tags.values():
            side = next(s for s in c.tags if c.tags[s] == "floor")
            color = TURQ if c in cells else PALE
        elif c in cells and cells[c][0].sign == 1:
            side = next(
                s
                for s, ids in enumerate(c.faces)
                if set(c.v[ids]) == set(cells[c][0].vertices)
            )
            color = GOLD
        else:
            continue
        x, z = poly(c, c.faces[side])
        ax.fill(x, z, facecolor=color, edgecolor=INK, linewidth=0.7)
    for key, pair in zip(body.faces, m.internal, strict=True):
        if key != "mantle":
            continue
        c, s, _ = pair[0]
        if c in cells:
            ids = [j for j in c.faces[s] if m.xyz[c.v[j], 1] == y]
            x, z = poly(c, ids)
            ax.plot(x, z, c=INK, lw=2.2)
    ax.set_aspect("equal")
    ax.set_xlabel("X  (mm)", color=GRAY)
    ax.set_ylabel("Z  (mm)", color=GRAY)
    ax.tick_params(colors=GRAY)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.margins(0.03)
    ax.set_axisbelow(True)
    ax.grid(color=PALE)


def cut(ax):
    ax.set(xlim=(-1.8, 2.4), ylim=(-1.45, 1.52))
    ax.axis("off")
    for x, z, w, h, color in [
        (-1.7, -1.23, 1.7, 1.23, LILAC),
        (0, -1.23, 2, 1.23, GOLD),
        (0, 0, 2, 1.23, TURQ),
        (2, -1.23, 0.29, 2.46, PALE),
    ]:
        ax.add_patch(Rectangle((x, z), w, h, facecolor=color, edgecolor="white"))
    ax.plot([-1.7, 0, 0], [0, 0, 1.23], color=INK, lw=2)
    ax.plot([0, 2.29], [0, 0], color=INK, lw=2)
    ax.plot([0, 0], [-1.23, 0], color=INK, lw=1)
    ax.plot([2, 2], [0, 1.23], color=BLUE, lw=3)
    ax.plot([2, 2], [-1.23, 0], color=INK, lw=1)
    ax.text(
        -0.92, 0.78, "Pocket\n(void)", ha="center", va="center", color=GRAY, fontsize=13
    )
    ax.text(1.05, 0.90, "Plug", ha="center", fontsize=12, weight="bold", color=INK)
    ax.text(
        1.05, -0.96, "Outer lip", ha="center", fontsize=12, weight="bold", color=INK
    )
    ax.text(-0.9, -0.96, "Wall", ha="center", fontsize=12, weight="bold", color=INK)
    ax.text(1.14, 0.11, "C⁰ mantle", ha="center", color=INK, fontsize=11)
    ax.text(
        2.15,
        0.59,
        "Axial join",
        rotation=90,
        color=BLUE,
        ha="center",
        va="center",
        fontsize=10,
    )
    ax.text(
        -0.12,
        0.85,
        "Floor",
        ha="center",
        va="center",
        rotation=90,
        color=INK,
        fontsize=10,
    )
    for a, b in [(1, 1), (1, -1), (-1, -1)]:
        ax.scatter(
            np.array([0.29, 0.50]) * a,
            np.array([0.29, 0.50]) * b,
            s=54,
            color=INK,
            edgecolor="white",
            linewidth=1,
            zorder=3,
        )
    ax.annotate(
        "",
        xy=(2.25, -1.36),
        xytext=(-1.65, -1.36),
        arrowprops={"color": GRAY, "arrowstyle": "->"},
    )
    ax.text(-0.35, -1.32, "Depth  Y", fontsize=9, color=GRAY, ha="right", va="bottom")


def diagram(root):
    fig = plt.figure(figsize=(14, 6.6), facecolor="white")
    text(fig, 0.036, 0.925, "Where does the extra freedom go?", 21, "bold")
    text(
        fig,
        0.037,
        0.845,
        "Mixed partition A   /   34 curved arcs, 102 incident cells.   Light grey: no transverse modes added.",
        13,
        color=GRAY,
    )
    box(fig, 0.036, 0.799, 0.928, 0.003, INK)
    text(fig, 0.038, 0.74, "X–Z section at the floor   /   actual geometry", 14, "bold")
    text(fig, 0.59, 0.74, "Local depth section   /   schematic", 14, "bold")
    footprint(fig.add_axes([0.071, 0.24, 0.46, 0.43]))
    cut(fig.add_axes([0.57, 0.196, 0.396, 0.48]))
    box(fig, 0.036, 0.158, 0.928, 0.002, INK)
    text(
        fig,
        0.037,
        0.100,
        "The 34 inner cells (green) and 34 outer cells (orange) share the mantle trace.   The 34 wall cells (purple) close the outer trace.",
        11,
        "bold",
    )
    text(
        fig,
        0.037,
        0.042,
        "Dots: new lip and wall probes at 0.43 and 0.74 mm offsets.    Only the three axial joins in the plug can be C¹; the mantle stays C⁰.",
        11,
        color=GRAY,
    )
    fig.savefig(root / "placement.png", dpi=155)
    plt.close(fig)


PANEL = {"old": "Original", "fresh": "Prior holdout", "reserve": "New holdout"}
LOADS = [("P", "Pressure"), ("U", "Prescribed displacement")]


def comparison(root, report, panel):
    fig = plt.figure(figsize=(18, 7.8), facecolor="white")
    text(
        fig,
        0.026,
        0.938,
        "Blind floor    /    Tensor difference to FEM N1  (%)     •     "
        + PANEL[panel]
        + " sites",
        22,
        "bold",
    )
    text(
        fig,
        0.027,
        0.864,
        "H   all hexes       A   16 prisms at the turns             0   quadratic C⁰          c → d   cubic C⁰, before → after          s → e   cubic C¹, before → after",
        13,
        color=GRAY,
    )
    box(fig, 0.026, 0.82, 0.948, 0.003, INK)
    for i, label in enumerate(LABELS):
        y = 0.629 - i * 0.056
        text(fig, 0.026, y, label, 11, "bold" if i == 4 else "normal")
        text(
            fig,
            0.129,
            y,
            str(report["P"][panel][GROUPS[i]]["n"]),
            10,
            "normal",
            GRAY,
            "right",
        )
    text(fig, 0.026, 0.69, "Region", 12, "bold")
    text(fig, 0.129, 0.69, "n", 11, "bold", GRAY, "right")
    names = [k + f for k in "HA" for f in "0cdse"]
    for j, (load, title) in enumerate(LOADS):
        left = 0.142 + j * 0.425
        text(fig, left, 0.756, load + "   /   " + title, 15, "bold")
        for k, name in enumerate(("FEM", *names)):
            x = left + k * 0.037
            text(fig, x + 0.0178, 0.69, name, 11, "bold", INK, "center")
            for i, key in enumerate(GROUPS):
                y = 0.629 - i * 0.056
                row = report[load][panel][key]
                if k:
                    r = row["results"][name]
                    v = r["N1"]["tensor"]
                    fg, bg = COLORS[r.get("Njoint", r["Ngate"])]
                else:
                    v = row["spread"]["N"]["tensor"]
                    fg, bg = INK, "#dbe8f6"
                box(fig, x, y - 0.025, 0.0356, 0.05, bg)
                text(
                    fig,
                    x + 0.0178,
                    y,
                    "%.2f" % (100 * v),
                    10.7,
                    "bold" if not k or name[1] in "de" else "normal",
                    fg,
                    "center",
                )
    box(fig, 0.026, 0.179, 0.948, 0.002, INK)
    text(
        fig,
        0.027,
        0.13,
        "FEM: N0–N1 spread.    Grey: spread > 5%.    Green: local checks pass.    Orange: at least one fails.    The central outer lip is the target.",
        12,
        "bold",
    )
    text(
        fig,
        0.027,
        0.064,
        "Tensor and von Mises each ≤ 10%, neither > 2 percentage points worse than its own 0 or the axial parent.    C¹ applies only at the axial joins.",
        12,
        color=GRAY,
    )
    fig.savefig(root / (panel + ".png"), dpi=145)
    plt.close(fig)


def target(root, scores):
    fig = plt.figure(figsize=(14, 7.8), facecolor="white")
    text(
        fig,
        0.039,
        0.93,
        "Outer lip    /    Same test, three sets of points",
        21,
        "bold",
    )
    text(
        fig,
        0.04,
        0.858,
        "Mixed partition A   •   208 points in the central band per set.    Tensor difference to N1 (%)    /    hollow circles: difference to N0.",
        12,
        color=GRAY,
    )
    box(fig, 0.04, 0.807, 0.918, 0.003, INK)
    y = np.array([9.15, 8.15, 7.15, 5.75, 4.75, 3.75, 2.35, 1.35, 0.35])
    for a, (load, title) in enumerate(LOADS):
        left = 0.194 + 0.387 * a
        ax = fig.add_axes([left, 0.205, 0.352, 0.505])
        ax.set_facecolor("white")
        text(fig, left, 0.759, load + "   /   " + title, 15, "bold")
        ax.set_ylim(-0.35, 9.85)
        ax.set_xlim(0, 20)
        ax.grid(axis="x", color="#dbe6ee")
        ax.set_axisbelow(True)
        ax.set_xticks(np.arange(0, 21, 5))
        ax.set_yticks(y, ["A0", "As", "Ae"] * 3)
        ax.tick_params(length=0, pad=7, colors=INK, labelsize=11)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.axvline(10, ls="--", color=AMBER, lw=1.5, zorder=3)
        for line in (6.45, 3.05):
            ax.axhline(line, color=PALE, lw=1.4)
        for i, panel in enumerate(["reserve", "fresh", "old"]):
            if not a:
                text(
                    fig,
                    0.039,
                    0.205 + 0.505 * (y[1 + 3 * i] + 0.35) / 10.2,
                    PANEL[panel],
                    11,
                    "bold",
                )
            item = scores[load][panel]["band-adjacent"]
            for k, (key, color) in enumerate(
                [("A0", "#b3c7d7"), ("As", BLUE), ("Ae", TEAL)]
            ):
                row = item["results"][key]
                v, u = [row[t]["tensor"] * 100 for t in ("N1", "N0")]
                h = y[3 * i + k]
                ax.barh(h, v, 0.66, color=color)
                ax.scatter(u, h, s=48, facecolor="white", edgecolor=INK, zorder=4)
                ax.text(
                    max(v, u) + 0.42,
                    h,
                    f"{v:.2f}",
                    color=INK,
                    ha="left",
                    va="center",
                    weight="bold",
                    size=11,
                )
    text(
        fig,
        0.04,
        0.097,
        "A0   quadratic C⁰          As   axial cubic C¹          Ae   axial cubic C¹ + transverse modes          Dashed line: 10% tensor threshold",
        11,
        "bold",
    )
    text(
        fig,
        0.04,
        0.04,
        "The panels have different fixed offsets from the edge.    All three are scored separately.    Both FEM levels are discrete controls, not exact values.",
        10.7,
        color=GRAY,
    )
    fig.savefig(root / "target.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if "--results" not in sys.argv:
        diagram(root)
    if "--placement" not in sys.argv:
        report = json.loads((root / "scores.json").read_text())
        for panel in PANEL:
            comparison(root, report, panel)
        target(root, report)
