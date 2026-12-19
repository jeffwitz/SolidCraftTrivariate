"""Visualize numerical construction coordinates. No printer or geometry export."""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap
from fixtures import plate, wall, exterior, native_rims
from morph import build
from radial import Morph

navy = "#183348"
green = "#007970"
orange = "#d05b24"
grey = "#547084"
background = "#f3f6f7"
colors = LinearSegmentedColormap.from_list(
    "blend", [green, "#50a891", "#b7ab58", orange]
)
plt.rcParams.update({"font.family": "Lato", "pdf.fonttype": 42, "font.size": 12})


def outline(ax, loop, c, lw=1, **kw):
    ax.plot(*np.vstack((loop, loop[0])).T, color=c, lw=lw, **kw)


def scene(ax, loops):
    ax.set_aspect("equal")
    ax.axis("off")
    ax.margins(0.02)
    for i, loop in enumerate(loops):
        ax.fill(*loop.T, color="white" if i else background)
        outline(ax, loop, navy, 2)


def caption(f, num, title, sub):
    f.text(
        0.04, 0.952, num + "    " + title, color=navy, weight="bold", size=19, va="top"
    )
    f.text(0.04, 0.881, sub, color=grey, va="top", size=12.4)


def annulus(pdf):
    g = build([exterior(), wall()], 0.8, 0.4)
    chart = Morph(g, *native_rims())
    t = np.arange(4096) * np.pi / 2048
    corners = chart.rims[1].starts - chart.center
    t = np.sort(np.r_[t, np.arctan2(corners[:, 1], corners[:, 0]) % (2 * np.pi)])
    uv = np.linspace(0, 1, 19)
    xy = chart.grid(t, uv)
    np.savez_compressed(
        "map.npz",
        theta=t,
        radial=uv,
        points=xy,
        center=chart.center,
        free_controls=chart.rows,
    )
    f = plt.figure(figsize=(12.2, 7.3))
    caption(
        f,
        "01",
        "Du retrait spline au contour extérieur",
        "Coupe X–Z à Y = −20 mm. Les deux bords sont imposés ; seules les lignes intermédiaires sont libres.",
    )
    a = f.add_axes([0.02, 0.09, 0.715, 0.72])
    scene(a, [xy[-1], xy[0]])
    for i in np.arange(48) * np.pi / 24:
        j = np.searchsorted(t, i)
        a.plot(*xy[:, j].T, color="#b5c8ce", lw=0.8)
    for v, p in zip(uv[1:-1], xy[1:-1]):
        outline(a, p, colors(v), 1.2)
    a.text(
        *chart.center,
        "Ouverture spline",
        ha="center",
        va="center",
        color=navy,
        weight="bold",
    )
    a.plot([-32, -22], [3, 3], lw=2, c=navy)
    a.text(
        -27,
        4,
        "10 mm",
        ha="center",
        color=navy,
        size=10,
        bbox=dict(facecolor="white", edgecolor="none", pad=1),
    )
    b = f.add_axes([0.75, 0.48, 0.225, 0.32])
    b.set_title("Guides du calcul", color=navy, weight="bold", size=13)
    scene(b, [xy[-1], xy[0]])
    for v in (0, 0.25, 0.5, 0.75, 1):
        for p in g.level(v):
            outline(b, p, colors(v), 1.1)
    for y, c, s in [
        (0.405, navy, "Bords de la pièce"),
        (0.343, green, "Côté ouverture"),
        (0.281, orange, "Côté contour extérieur"),
        (0.219, "#90aeb7", "Direction radiale"),
    ]:
        f.add_artist(plt.Line2D([0.748, 0.78], [y, y], color=c, lw=2))
        f.text(0.79, y, s, va="center", color=navy, size=11)
    f.text(
        0.04,
        0.048,
        "Carte de construction numérique. Les tracés intérieurs ne sont pas des cordons à pas constant.",
        color=grey,
    )
    f.savefig("morph.png", dpi=165)
    pdf.savefig(f)
    plt.close(f)


def multi(pdf):
    g = build(plate(), 0.8, 0.4)
    f = plt.figure(figsize=(12.2, 7.3))
    caption(
        f,
        "02",
        "Une plaque concave, trois ouvertures",
        "Les courbes se rejoignent dans la matière. Une seule carte annulaire ne suffit plus aux deux bifurcations.",
    )
    a = f.add_axes([0.025, 0.11, 0.58, 0.69])
    scene(a, g.rims)
    first, last = [e[0] for e in g.merges]
    levels = [first / 2, (first + last) / 2, last * 1.35]
    for s in [0, *levels, 0.11, 0.19, 0.3, 0.43, 0.59, 0.78, 1]:
        for p in g.level(s):
            outline(a, p, colors(s), 1.2)
    for i, (_, k, _, _) in enumerate(g.merges, 1):
        x, y = g.points[k]
        a.scatter(x, y, marker="D", s=56, color="#ac2856", edgecolors="white", zorder=4)
        a.annotate(
            str(i),
            (x, y),
            xytext=(0, 8),
            textcoords="offset points",
            ha="center",
            weight="bold",
            color="#ac2856",
            bbox=dict(facecolor="white", edgecolor="none", pad=1),
        )
    for i, v in enumerate(levels):
        ax = f.add_axes([0.62, 0.592 - i * 0.253, 0.36, 0.196])
        scene(ax, g.rims)
        rings = g.level(v)
        ax.set_title(
            [
                "Avant la première fusion · 3 boucles",
                "Entre les fusions · 2 boucles",
                "Après la seconde fusion · 1 boucle",
            ][i],
            size=11,
            color=navy,
            weight="bold",
            pad=1,
        )
        for p, c in zip(rings, [green, orange, "#614a91"]):
            outline(ax, p, c, 2)
    f.text(
        0.04,
        0.048,
        "Losanges : événements du champ de guidage, pas des contacts physiques mesurés entre cordons.",
        color=grey,
    )
    f.savefig("mergers.png", dpi=165)
    pdf.savefig(f)
    plt.close(f)


def compatibility(pdf):
    from branches import Branches
    from matplotlib.collections import LineCollection
    from medial import metric_groups

    g = build(plate(), 0.8, 0.4)
    plan = Branches(g)
    f = plt.figure(figsize=(12.8, 7.1))
    caption(
        f,
        "03",
        "Ne raccorder que les branches compatibles",
        "Même plaque, deux critères : rencontre de fronts à vitesse égale et fusion des lignes du champ de guidage.",
    )
    left = f.add_axes([0.025, 0.245, 0.455, 0.51])
    right = f.add_axes([0.52, 0.245, 0.455, 0.51])
    scene(left, g.rims)
    scene(right, g.rims)
    for ax, title in [(left, "Compétition des distances"), (right, "Morphing retenu")]:
        ax.set_title(title, weight="bold", color=navy, pad=7)
        for i, p in enumerate(g.rims[1:], 1):
            ax.text(
                *p.mean(0),
                str(i),
                va="center",
                ha="center",
                color=navy,
                weight="bold",
                size=14,
                zorder=6,
            )
    for p in g.collars:
        outline(left, p, grey, 0.65)
    for (i, j), (lines, d) in plan.contacts.items():
        left.add_collection(
            LineCollection(
                lines, linewidths=2.3 if i else 1.15, colors=orange if i else grey
            )
        )
    groups = metric_groups(len(g.rims) - 1, plan.contacts)
    common = sorted([p for p in groups if len(p) == 2])
    assert common == [(2, 3)] and [r.holes for r in plan.reserved] == [(1, 2)]
    # Plot full loops, not chords joining resampled rails.
    for b in sorted(plan.bands, key=lambda b: -len(b.holes)):
        lo = plan.loop(b, b.low)
        hi = plan.loop(b, b.high)
        right.fill(*hi.T, color="#d9efec")
        right.fill(*lo.T, color="#ffcaab" if len(b.holes) > 1 else background)
        for t in np.linspace(b.low, b.high, 9 if len(b.holes) > 1 else 4):
            outline(right, plan.loop(b, t), green, 1 if t in (b.low, b.high) else 0.7)
    for p in g.rims[1:]:
        right.fill(*p.T, color="white", zorder=3)
        outline(right, p, navy, 1.8, zorder=4)
    for x, head, msg in [
        (
            0.25,
            "Distance : 2 et 3 se rejoignent d’abord",
            "Orange : séparatrices entre trous. Gris : avec le bord externe.",
        ),
        (
            0.75,
            "Guide : 1 et 2 fusionnent d’abord",
            "Vert : bandes compatibles. Pêche : transition à construire.",
        ),
    ]:
        f.text(x, 0.19, head, ha="center", color=navy, weight="bold", size=12.4)
        f.text(x, 0.138, msg, ha="center", color=grey, size=10.6)
    f.text(
        0.5,
        0.06,
        "Deux boucles de chaque côté, mais pas les mêmes trous : aucun raccord direct entre {1, 2} et {2, 3}.",
        color="#a04221",
        weight="bold",
        size=12,
        ha="center",
    )
    f.savefig("compatibility.png", dpi=165)
    pdf.savefig(f)
    plt.close(f)


if __name__ == "__main__":
    with PdfPages("morphing.pdf") as pdf:
        annulus(pdf)
        multi(pdf)
        compatibility(pdf)
