"""Corresponding sections and raw conditioning witnesses, not stress maps."""

from pathlib import Path
import json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from scipy.interpolate import BPoly
from section import plane
from construct import construct
from quality import sample


def outline(net):
    return np.vstack(
        [
            BPoly(np.array(c, float)[:, None, :], [0, 1])(np.linspace(0, 1, 25))
            for c in (net[:, 0], net[-1], net[::-1, -1], net[0, ::-1])
        ]
    )


def render(ax, nets, records, key):
    colors = {"proved": "#d6eeeb", "uncapped": "#f3a475"}
    shapes = [outline(n) for n in nets]
    ax.add_collection(
        PolyCollection(
            shapes,
            edgecolors="#263b55",
            linewidth=0.45,
            facecolors=[colors[r["status"]] for r in records],
        )
    )
    ax.autoscale_view()
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    i = np.argmax([r["max_sample"] for r in records])
    xy, j = sample(nets[i], np.linspace(0, 1, 9))
    hit = np.unravel_index(np.linalg.cond(j).argmax(), (9, 9))
    mat = j[hit]
    p = xy[hit]
    print(
        key,
        "index",
        i,
        "point",
        p,
        "local grid",
        hit,
        "kappa",
        np.linalg.cond(mat),
        "column norms",
        np.linalg.norm(mat, axis=0),
        "angle sine",
        np.linalg.det(mat) / np.prod(np.linalg.norm(mat, axis=0)),
    )
    ax.plot(*p, "o", color="#b51449", markersize=5)


def main():
    fig, axes = plt.subplots(3, 2, figsize=(13, 13.8))
    fig.subplots_adjust(
        left=0.055, right=0.99, top=0.913, bottom=0.01, hspace=0.15, wspace=0.02
    )
    fig.text(
        0.055,
        0.965,
        "Same physical section, two parameterizations",
        fontsize=20,
        weight="bold",
        color="#13334c",
    )
    fig.text(
        0.055,
        0.935,
        "Teal: proved κ₂ ≤ 50     /     Orange: no such proof     /     Red dot: worst sampled κ₂     /     Not a stress plot",
        fontsize=12,
        color="#425a68",
    )
    for row, (name, label) in enumerate(
        [("bottom", "Bottom, XY"), ("top", "Top, XY"), ("front", "Bevel mouth, XZ")]
    ):
        data = json.loads(Path(name + "-section.json").read_text())
        base = plane(name)
        for col, (key, title) in enumerate([("native", "Native"), ("ring", "O-grid")]):
            ax = axes[row, col]
            m = data[key]
            items = data["records" if col == 0 else "ring_records"]
            render(ax, base if col == 0 else construct(base), items, name + " " + key)
            ax.set_title(
                f"{title}    /    {m['count']} quads    /    {100 * m['proved_area']:.2f}% area proved",
                fontsize=12,
                weight="bold",
                color="#13334c",
            )
            if not col:
                ax.set_ylabel(label, fontsize=13, weight="bold")
    fig.savefig("ogrids.png", dpi=165)


if __name__ == "__main__":
    main()
