"""Small diagnostic plots drawn from the replay. No smoothing across interfaces."""

import argparse
import csv
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from ledger import read, TET
from stress import tensor, principal
from meridian import STATION

INK = "#142e43"
BLUE = "#3065aa"
RUST = "#b64221"
GREEN = "#007765"
GRAY = "#516677"
RULE = "#dce4e7"


def table(path):
    with path.open(newline="") as src:
        return list(csv.DictReader(src))


def axis(ax):
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color(RULE)
    ax.tick_params(length=0, pad=6, colors=GRAY, labelsize=10)
    ax.grid(axis="y", color=RULE, linewidth=0.7)
    ax.set_axisbelow(True)


def title(fig, main, note):
    fig.text(0.05, 0.94, main, size=22, weight="bold", color=INK, va="top")
    fig.text(0.05, 0.865, note, size=12, color=GRAY, va="top")


def sector(ax, fr):
    x, z = 26, 102
    t = np.linspace(0, np.pi / 2, 120)
    u = 30 - 5 * np.cos(t)
    v = 105 - 5 * np.sin(t)
    ax.fill([21, 25, *u, 33, 33, 21], [108, 108, *v, 100, 96, 96], facecolor="#dae7f6")
    ax.plot([25, 25, *u, 33], [108, 105, *v, 100], color=INK, lw=2.2)
    for r, h in [(25, 0), (10, 100)]:
        ax.plot([x, r], [z, h], lw=1.6, color=BLUE)
    ax.scatter([x], [z], color=RUST, edgecolor="white", s=92, zorder=4)
    degree = ["37.4°", "82.3°", "60.3°"]
    for (r, h), s in zip([(22.65, 103), (24.1, 100), (27.3, 99)], degree, strict=True):
        ax.text(
            r,
            h,
            s.replace(".", ",") if fr else s,
            color=INK,
            ha="center",
            size=11,
            weight="bold",
        )
    ax.annotate(
        "36,87°" if fr else "36.87°",
        (x, z),
        xytext=(28.15, 103.8),
        arrowprops=dict(arrowstyle="-", color=RUST),
        color=RUST,
        size=12,
        weight="bold",
    )
    ax.text(25.3, 106, "0°", color=INK, fontsize=10)
    ax.text(30, 100.35, "90°", color=INK, fontsize=10)
    ax.set(xlim=(21, 32), ylim=(96.7, 107), aspect="equal")
    ax.axis("off")


def arc_line(ax, d, color, lw, split=False):
    a = np.asarray(d["angles"])
    y = principal(tensor([v["stress"] for v in d["points"][: len(a)]]))
    part = (a >= 0) & (a <= 90)
    for keep in [(a < STATION) & part, (a > STATION) & part] if split else [part]:
        ax.plot(a[keep], y[keep], color=color, lw=lw)


def shoulder_figure(raw, charts, out, fr):
    fig = plt.figure(figsize=(14, 7.3))
    title(
        fig,
        "Comment le raccord perturbe la contrainte dans le congé"
        if fr
        else "How the join changes stress in the shoulder fillet",
        "Même arbre, même traction axiale de 100 MPa et mêmes 24 volumes. Contrainte principale maximale, sans lissage."
        if fr
        else "Same shaft, 100 MPa axial traction and 24 original volumes. Largest principal stress, with no averaging.",
    )
    geom = fig.add_axes([0.04, 0.244, 0.315, 0.548])
    sector(geom, fr)
    ax = fig.add_axes([0.422, 0.24, 0.533, 0.485])
    axis(ax)
    ax.axvline(STATION, color=GRAY, alpha=0.6, ls=(0, (2, 3)), lw=1)
    ref = read(raw / "axis/axis-64-q6.json")[0]
    ax.plot(
        ref["angles"], principal(tensor(ref["stress"])), lw=4.5, color=INK, alpha=0.8
    )
    arc_line(ax, read(raw / "native-diagnostic/original-5.json"), RUST, 2.4, True)
    arc_line(
        ax, read(raw / "knots/original-5-interior-3-endpoints.json"), GREEN, 2, True
    )
    if charts is not None:
        data = [
            r
            for r in table(charts / "fillet.csv")
            if r["method"] == TET and r["grid"] == "uniform"
        ]
        xx, yy = zip(
            *[
                (float(r["angle_deg"]), float(r["principal_MPa"]))
                for r in data
                if float(r["size_mm"]) == min(float(t["size_mm"]) for t in data)
            ],
            strict=True,
        )
        ax.scatter(
            xx, yy, s=45, edgecolor=BLUE, facecolor="white", linewidth=1.7, zorder=5
        )
    ax.set(
        xlim=(-1, 91),
        ylim=(0, 260),
        xlabel="Angle le long du congé (°)" if fr else "Angle along the fillet (°)",
        ylabel="MPa",
        xticks=range(0, 91, 15),
    )
    labels = (
        [
            ("IGA initiale · 49 440", RUST),
            ("IGA, essai · 89 904", GREEN),
            ("Référence 2D", INK),
            ("Code_Aster", BLUE),
        ]
        if fr
        else [
            ("IGA · 49,440", RUST),
            ("IGA control · 89,904", GREEN),
            ("Axisymmetric", INK),
            ("Code_Aster", BLUE),
        ]
    )
    handles = [
        Line2D([], [], lw=2.3, color=c, label=s)
        if c != BLUE
        else Line2D([], [], ls="", color=c, label=s, marker="o", mfc="white", mew=1.5)
        for s, c in labels
    ]
    ax.legend(
        handles=handles[: 4 if charts is not None else 3],
        loc="upper center",
        bbox_to_anchor=(0.50, 1.15),
        ncol=4,
        frameon=False,
        fontsize=9.6,
        handlelength=1.65,
        columnspacing=1.23,
    )
    ax.annotate(
        "36,87°" if fr else "36.87°",
        (STATION, 235),
        xytext=(42, 235),
        color=GRAY,
        fontsize=10,
    )
    fig.text(
        0.05,
        0.179,
        "Coupe méridienne au point de raccord" if fr else "Meridian at the joint",
        size=12,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.05,
        0.132,
        "Trois secteurs réguliers composent les 180°."
        if fr
        else "Three regular sectors sum to 180°.",
        size=10,
        color=GRAY,
    )
    fig.text(
        0.05,
        0.05,
        "Essai de raffinement interne sur une seule pièce. Les points Code_Aster sont des contraintes nodales reconstruites. Azimut 0°."
        if fr
        else "Interior knot experiment on one part. Code_Aster markers show recovered nodal stress. Azimuth 0°.",
        color=GRAY,
        fontsize=10,
    )
    fig.savefig(out / "shoulder.png", dpi=154)
    plt.close(fig)


def convergence(charts, out, fr):
    data = table(charts / "ledger.csv")
    energy = table(charts / "energy.csv")
    titles = (
        [
            "Patte · symétrique",
            "Patte · antisymétrique",
            "Équerre",
            "Arbre épaulé",
            "Pont",
            "Bride",
            "Platine",
            "Levier",
            "Chape",
            "Bielle",
        ]
        if fr
        else [
            "Lug · symmetry",
            "Lug · antisymmetry",
            "Bracket",
            "Stepped shaft",
            "Bridge",
            "Flange",
            "Plate",
            "Lever",
            "Fork",
            "Rod",
        ]
    )
    fig, axes = plt.subplots(2, 5, figsize=(17, 8.4))
    fig.subplots_adjust(
        left=0.055, right=0.98, bottom=0.168, top=0.712, hspace=0.6, wspace=0.31
    )
    title(
        fig,
        "Énergie de déformation selon le nombre d’inconnues"
        if fr
        else "Strain energy by displacement count",
        "Écart signé en % par rapport à la plus grande énergie Code_Aster de chaque cas. Échelle verticale propre à chaque graphique."
        if fr
        else "Signed difference from each case’s largest Code_Aster energy, in %. Each panel has its own vertical scale.",
    )
    grids = [
        ("IGA", "uniform", GREEN, "o"),
        ("IGA", "clamps", GREEN, "s"),
        ("IGA", "edges", GREEN, "^"),
        (TET, "uniform", BLUE, "o"),
        (TET, "graded", BLUE, "^"),
    ]
    labels = (
        [
            "IGA uniforme",
            "IGA appuis",
            "IGA appuis et arêtes",
            "Tet10 uniforme",
            "Tet10 raffiné",
        ]
        if fr
        else [
            "IGA uniform",
            "IGA supports",
            "IGA supports + edges",
            "Tet10 uniform",
            "Tet10 graded",
        ]
    )
    handles = []
    for (_, _, color, mark), name in zip(grids, labels, strict=True):
        handles.append(
            Line2D(
                [],
                [],
                color=color,
                marker=mark,
                mfc="white",
                mew=1.6,
                lw=1.5,
                label=name,
            )
        )
    fig.legend(
        handles=handles,
        ncol=5,
        frameon=False,
        bbox_to_anchor=(0.5, 0.815),
        loc="upper center",
        fontsize=11,
    )
    for ax, check, name in zip(axes.ravel(), energy, titles, strict=True):
        axis(ax)
        select = [
            r for r in data if (r["case"], r["step"]) == (check["case"], check["step"])
        ]
        ax.axhline(0, color=GRAY, lw=1, ls="--")
        for method, grade, color, marker in grids:
            group = sorted(
                [
                    r
                    for r in select
                    if r["method"] == method
                    and r["grid"] == grade
                    and r["status"] == "solved"
                ],
                key=lambda r: -float(r["size_mm"]),
            )
            x = [float(r["unknowns"]) / 1000 for r in group]
            y = [
                100 * (float(r["strain_energy_mJ"]) / float(check["tet_mJ"]) - 1)
                for r in group
            ]
            ax.plot(
                x, y, marker=marker, lw=1.45, color=color, ms=5.8, mfc="white", mew=1.5
            )
        ax.set_xscale("log")
        ax.set_title(name, loc="left", weight="bold", color=INK, fontsize=12, pad=12)
        ax.set_xlim(0.7, 570)
        ax.set_xticks([1, 10, 100, 500], ["1", "10", "100", "500"])
        ax.tick_params(which="minor", length=0)
        ax.margins(y=0.16)
    fig.text(
        0.51,
        0.092,
        "Milliers d’inconnues de déplacement · échelle logarithmique"
        if fr
        else "Thousands of displacement unknowns · logarithmic scale",
        color=GRAY,
        size=11,
        ha="center",
    )
    fig.text(
        0.05,
        0.038,
        "Seuls les calculs terminés sont tracés. Les deux pas de la patte sont indépendants. Une énergie supérieure ne prouve pas une précision supérieure."
        if fr
        else "Only completed grids are drawn. The two lug steps are separate. A larger energy does not prove higher accuracy.",
        color=GRAY,
        size=10,
    )
    fig.savefig(out / "energy.png", dpi=154)
    plt.close(fig)


def history(stress, out, fr):
    measures = table(stress / "profiles.csv")
    traction = table(stress / "interfaces.csv")
    names = [
        "original-5",
        "knots-original-5-tangent-2",
        "knots-original-5-interior-2",
        "knots-original-5-interior-2-endpoints",
        "knots-original-5-interior-3-endpoints",
    ]
    titles = (
        [
            "Initial",
            "Tangente seule",
            "Vers l’intérieur",
            "Intérieur + contacts",
            "Un niveau de plus",
        ]
        if fr
        else [
            "Baseline",
            "Tangent only",
            "Into the solid",
            "Interior + contacts",
            "One more level",
        ]
    )
    labels = []
    values = []
    for tag, label in zip(names, titles, strict=True):
        group = [r for r in measures if r["run"] == tag]
        dof = int(group[0]["unknowns"])
        labels.append(
            label + "\n" + (f"{dof:,}".replace(",", " ") if fr else f"{dof:,}")
        )
        values.append(
            [
                max(abs(float(x["gap_0p001_MPa"])) for x in group),
                max(float(x["traction_MPa"]) for x in traction if x["run"] == tag),
                max(float(x["component_pct"]) for x in group),
            ]
        )
    fig, axes = plt.subplots(1, 3, figsize=(14, 6.6), sharey=True)
    fig.subplots_adjust(left=0.205, right=0.969, top=0.705, bottom=0.175, wspace=0.18)
    title(
        fig,
        "Où placer les nœuds de calcul" if fr else "Where to insert analysis knots",
        "Même géométrie, même charge. Chaque variante conserve tous les nœuds du calcul initial."
        if fr
        else "Same geometry and load. Each variant keeps every original knot.",
    )
    titles = (
        ["Saut de σ₁ (MPa)", "Saut de traction (MPa)", "Erreur par composante (%)"]
        if fr
        else ["Principal gap (MPa)", "Traction jump (MPa)", "Component error (%)"]
    )
    for col, (ax, caption) in enumerate(zip(axes, titles, strict=True)):
        vals = np.asarray(values)[:, col]
        ax.spines[:].set_visible(False)
        ax.tick_params(axis="both", length=0, labelsize=10, colors=INK)
        ax.set_yticks(range(len(labels)), labels)
        ax.set_title(caption, color=INK, weight="bold", pad=16, size=12)
        ax.set_xlim(0, vals.max() * 1.23)
        ax.xaxis.set_visible(False)
        for i, v in enumerate(vals):
            color = RUST if i < 2 else GREEN
            ax.barh(i, v, height=0.48, color=color, alpha=0.78 if i != 4 else 1)
            txt = f"{v:.2f}"
            start = 5.52 if col == 2 and 4 <= v <= 5 else v + vals.max() * 0.035
            ax.text(
                start, i, txt.replace(".", ",") if fr else txt, va="center", color=INK
            )
        if col == 2:
            ax.axvline(5, ls="--", color=GRAY, lw=1.3)
    axes[0].invert_yaxis()
    fig.text(
        0.05,
        0.062,
        "Arbre épaulé · maximum des trois azimuts pour σ₁ et les composantes. Traction sur les interfaces à 0°. Trait pointillé à 5 % du pic de référence."
        if fr
        else "Stepped shaft · worst of three azimuths for principal and component error. Interface traction at 0°. Dashed line at 5% of the reference peak.",
        color=GRAY,
        fontsize=10,
    )
    fig.savefig(out / "knots.png", dpi=154)
    plt.close(fig)


def ray_errors(ref, data):
    from stress import vm, rotate

    samples = ref["inspection"]
    count = len(samples)
    target = tensor([s["stress"] for s in samples])
    delta = []
    for i, phi in enumerate(data["azimuths"]):
        pts = data["inside"][i * count : (i + 1) * count]
        actual = rotate(tensor([r["stress"] for r in pts]), phi)
        delta.append(abs(vm(actual) - vm(target)))
    worst = np.max(delta, axis=0) * 100 / principal(tensor(ref["stress"])).max()
    field = {
        (w["station"], w["h"], w["ray"]): v for w, v in zip(samples, worst, strict=True)
    }
    return np.array(
        [
            [field[station, h, ray] for ray in range(-75, 76, 25)]
            for station in (0, STATION, 90)
            for h in (5 * 0.01, 5 * 0.001, 5 * 0.0001, 5 * 0.00001)
        ]
    )


def ray_figure(raw, out, fr):
    from matplotlib.colors import LinearSegmentedColormap

    ref = read(raw / "axis/axis-64-q6.json")[0]
    fields = [
        read(raw / "native-diagnostic/original-5.json"),
        read(raw / "knots/original-5-boundary-3-endpoints.json"),
    ]
    names = (
        ["Grille initiale", "Nœuds ajoutés"] if fr else ["Original grid", "Extra knots"]
    )
    fig, axes = plt.subplots(1, 2, figsize=(14, 9))
    fig.subplots_adjust(left=0.18, right=0.965, bottom=0.16, top=0.73, wspace=0.12)
    title(
        fig,
        "Dans la matière, au voisinage du congé"
        if fr
        else "Just inside the material near the fillet",
        "Écart absolu de von Mises en % du pic principal de référence. Le maximum des trois azimuts est retenu pour chaque sonde."
        if fr
        else "Absolute von Mises error as a percentage of the reference principal peak. Each probe shows the largest error over three azimuths.",
    )
    low = LinearSegmentedColormap.from_list("low", ["#ecf6f7", "#9fd7d0"])
    high = LinearSegmentedColormap.from_list("high", ["#ffe5c4", "#912716"])
    labels = ["0°", "36,87°" if fr else "36.87°", "90°"]
    distances = ["50", "5", "0,5" if fr else "0.5", "0,05" if fr else "0.05"]
    for k, (ax, run) in enumerate(zip(axes, fields, strict=True)):
        a = ray_errors(ref, run)
        colors = np.where((a <= 5)[..., None], low(a / 5), high((a - 5) / 25))
        ax.imshow(colors, aspect="auto", interpolation="nearest")
        ax.set_xticks(range(7), [f"{i:+d}°" if i else "0°" for i in range(-75, 76, 25)])
        ax.set_yticks(range(12), distances * 3 if k == 0 else [""] * 12)
        ax.tick_params(length=0, pad=8, colors=INK, labeltop=True, labelbottom=False)
        ax.spines[:].set_visible(False)
        for pos in [3.5, 7.5]:
            ax.axhline(pos, color="white", linewidth=5)
        for (i, col), value in np.ndenumerate(a):
            val = f"{value:.2f}"
            ax.text(
                col,
                i,
                val.replace(".", ",") if fr else val,
                fontsize=10,
                color=("white" if value > 18 else INK),
                ha="center",
                va="center",
            )
        ax.set_title(
            names[k]
            + "   ·   "
            + (f"{run['free']:,}".replace(",", " ") if fr else f"{run['free']:,}"),
            pad=42,
            color=INK,
            weight="bold",
            size=14,
        )
    for i, t in enumerate(labels):
        axes[0].text(
            -1.6,
            1.5 + 4 * i,
            t,
            va="center",
            ha="right",
            color=BLUE,
            weight="bold",
            size=12,
        )
    fig.text(
        0.05,
        0.775,
        "Site      Dist. (µm)",
        color=GRAY,
        size=11,
    )
    fig.text(
        0.05,
        0.093,
        "Les colonnes indiquent l’angle par rapport à la normale intérieure. Les lignes donnent la distance au départ. La couleur change à 5 %."
        if fr
        else "Columns show directions from the inward normal. Rows show distance from the starting point. Colours change at the 5% threshold.",
        color=GRAY,
        size=11,
    )
    fig.text(
        0.05,
        0.048,
        "Échantillonnage direct des trois secteurs dans le plan méridien. Les parois droites sont contrôlées séparément dans le rapport."
        if fr
        else "Direct probes in the three sectors of a meridian. The adjoining straight walls are checked separately in the report.",
        color=GRAY,
        size=11,
    )
    fig.savefig(out / "interior.png", dpi=154)
    plt.close(fig)


if __name__ == "__main__":
    opt = argparse.ArgumentParser(description=__doc__)
    opt.add_argument("raw", type=Path)
    opt.add_argument("tables", type=Path)
    opt.add_argument("stress", type=Path)
    opt.add_argument("out", type=Path)
    opt.add_argument("--fr", action="store_true")
    args = opt.parse_args()
    args.out.mkdir(exist_ok=False, parents=True)
    shoulder_figure(args.raw, args.tables, args.out, args.fr)
    convergence(args.tables, args.out, args.fr)
    history(args.stress, args.out, args.fr)
    ray_figure(args.raw, args.out, args.fr)
