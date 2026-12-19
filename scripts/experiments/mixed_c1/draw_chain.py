"""Illustrate the reference cells and raw stress on a transverse material path."""

import sys

import matplotlib.pyplot as plt
import numpy as np

from chain import Chain
from test_chain import Patch, example, exercise, stress


def main(path):
    spans, sh = example()
    mesh = Chain(spans, sh)
    sol = exercise(spans, sh)[0]
    ref = Patch(mesh, sh)
    fig, ax = plt.subplots(
        3,
        1,
        figsize=(10, 7),
        sharex=True,
        layout="constrained",
        height_ratios=[1.6, 1, 1],
    )
    fig.suptitle(
        "Mixed C¹ chain   /   4 macro-charts, 20 cells, 29 interfaces",
        fontweight="bold",
        fontsize=15,
    )
    ax[0].set_title(
        "Reference section y = 0    •    dashed: projection of the sampling path at y = −½",
        loc="left",
        fontsize=10,
    )
    ax[0].set_ylabel("Reference z")
    for i, sp in enumerate(spans):
        lo, hi = map(float, mesh.cuts[i : i + 2])
        rev = mesh.mirror[i]
        for cell, tag, color in [
            ("near", "T₁ / H", "#bddaf4"),
            ("far", "T₂ / H", "#dbeaf8"),
            ("cap", "T₃ / P", "#c6ebdd"),
        ]:
            v = np.array(mesh.frames[i, cell][:3], float)[:, [0, 2]]
            ax[0].fill(*v.T, facecolor=color, edgecolor="#2a4864")
            ax[0].text(*v.mean(0), tag, fontsize=9, ha="center", va="center")
        for j in range(2):
            xx = np.linspace(lo + (hi - lo) * j / 2, lo + (hi - lo) * (j + 1) / 2, 61)
            u = (xx - lo) / (hi - lo)
            u = 1 - u if rev else u
            zz = 0.28 * np.cos(np.pi * u)
            ax[0].plot(xx, zz, ls="--", color="#b44d1d", lw=1.6)
            pts = np.stack([xx, np.full_like(xx, -0.5), zz], axis=1)
            c = "hex" if zz[len(zz) // 2] < 0 else "prism"
            X, _, g = sol.sample((i, c), pts)
            for k in (1, 2):
                ax[k].plot(
                    xx,
                    ref.stress(X)[:, 0, 0, k],
                    c="#173958",
                    lw=2.2,
                    label="Analytical" if i == j == 0 else None,
                )
                ax[k].plot(
                    xx[::10],
                    stress(g)[::10, 0, 0, k],
                    ls="none",
                    marker="o",
                    ms=5,
                    mfc="white",
                    mec="#ce5a1a",
                    label="Solved, raw" if i == j == 0 else None,
                )
    ax[0].set_xlim(0, float(mesh.cuts[-1]))
    ax[0].set_ylim(-1.07, 1.36)
    ax[1].set_ylabel("Bending  σₓₓ")
    ax[2].set_ylabel("Curvature change  σₓₓ")
    ax[2].set_xlabel("Reference x")
    for a in ax[1:]:
        for cut in mesh.cuts[1:-1]:
            a.axvline(float(cut), lw=1, ls=":", c="#647594")
        a.grid(axis="y", alpha=0.2)
        a.spines[["top", "right"]].set_visible(False)
    ax[2].legend(loc="upper left", ncol=2, frameon=False)
    fig.savefig(path, dpi=160)


if __name__ == "__main__":
    main(sys.argv[1])
