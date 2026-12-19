"""Draw native live leaf sections on the most populated axial join plane."""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.patches import Patch
from domain import data, af
from wall_space import records, hierarchy, leaves


def main():
    _, cells, _ = data()
    r = records()
    n = r["n"]
    groups = {}
    for i, j, s, sel in r["pairs"]:
        p = af.basis(cells[i], np.array([[0.5, 0.5, 1.0]]), positions_only=True)[0]
        groups.setdefault(round(float(p[1]), 7), []).append((i, s, sel))
    plane = max(groups, key=lambda key: len(groups[key]))
    print("axial planes and counts", {y: len(v) for y, v in groups.items()})
    strips = []
    walls = []
    polys = [[], [], []]
    line = np.linspace(0, 1, 7)
    square = np.concatenate(
        [
            np.column_stack([line, line * 0]),
            np.column_stack([line * 0 + 1, line]),
            np.column_stack([1 - line, line * 0 + 1]),
            np.column_stack([line * 0, 1 - line]),
        ]
    )
    for i, s, sel in groups[plane]:

        def xyz(uv):
            return af.basis(
                cells[i], np.column_stack([uv, np.ones(len(uv))]), positions_only=True
            )[:, [0, 2]]

        for a in range(2):
            strips.append(xyz(np.column_stack([line * 0 + a, line])))
        walls.append(xyz(np.column_stack([line, line * 0 + s])))
        masks = hierarchy(n, s, sel, 2)[0]
        for k in range(3):
            selected = np.array([(u, v) for level, u, v in leaves(masks) if level == k])
            if len(selected):
                uv = (selected[:, None, :] + square) / (n * 2**k)
                polys[k].extend(xyz(uv.reshape(-1, 2)).reshape(*uv.shape))
    allwall = np.vstack(walls)
    tips = allwall[[allwall[:, 0].argmin(), allwall[:, 0].argmax()]]
    colors = ["#d7e5ef", "#93d2cd", "#42aeac"]
    fig, axs = plt.subplots(1, 2, figsize=(11, 5.3), layout="constrained")
    for ax, p, title in zip(axs, tips, ["Left end", "Right end"]):
        for color, layer in zip(colors, polys):
            ax.add_collection(
                PolyCollection(layer, facecolors=color, edgecolors="#314b6488", lw=0.28)
            )
        ax.add_collection(LineCollection(strips, colors="#b64428", lw=1.1))
        ax.add_collection(LineCollection(walls, colors="#0d2f49", lw=2))
        ax.set(
            xlim=(p[0] - 3.4, p[0] + 3.4),
            ylim=(p[1] - 3, p[1] + 3),
            aspect="equal",
            xlabel="X (mm)",
            ylabel="Z (mm)",
        )
        ax.set_title(title + "  /  red: zero-jet strip boundaries", loc="left", size=11)
        ax.legend(
            handles=[
                Patch(color=c, label=t) for c, t in zip(colors, ["Seed", "L1", "L2"])
            ],
            ncol=3,
            fontsize=8,
            loc="lower center",
        )
    fig.suptitle(
        f"Native THB sections at Y = {plane:g} mm   /   marked strips only, not the full solid",
        fontweight="bold",
    )
    fig.savefig("section.png", dpi=150)


if __name__ == "__main__":
    main()
