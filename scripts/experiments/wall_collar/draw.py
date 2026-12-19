"""Draw the actual evaluated sections and the unfilled part of the stock."""

from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
from bands import bands
from collar_basis import smooth
from collar_replay import fixture
from geometry import net


def grid(ax, section):
    u = np.linspace(0, 1, 65)
    b = np.array([(1 - u) ** 3, 3 * u * (1 - u) ** 2, 3 * u * u * (1 - u), u**3]).T
    for i in range(len(section.spans)):
        for layer in (1, 0):
            c = np.array(net(section, i, layer, (0, 1)), float).reshape(4, 4, 4, 4)[
                :, :, 0, :2
            ]
            a = b @ c[:, 0]
            d = b @ c[:, -1]
            e = b @ c[0]
            f = b @ c[-1]
            ax.fill(
                *np.concatenate([a, f, d[::-1], e[::-1]]).T,
                color=("#b5ede5", "#e7eff8")[layer],
                linewidth=0,
            )
            ax.plot(*e.T, color="#5a7892", lw=0.8)
            ax.plot(*d.T, color=("#08766d", "#193654")[layer], lw=1)
            if not layer:
                ax.plot(*a.T, color="#163553", lw=1.4)
                if not smooth(section, i):
                    ax.plot(*a[0], "o", ms=4, color="#c0461b", zorder=5)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm)")
    ax.spines[:].set_visible(False)


def overview(ax, stock, low, high, front):
    _, (a, b), (z, t) = stock
    q = -front.depth[0]
    for y0, y1, z0, z1, color, label in [
        (a, b, z, low.depth[1], "#b5ede5", "Lower"),
        (a, b, high.depth[0], high.depth[1], "#b5ede5", "Upper"),
        (a, q, low.depth[1], high.depth[0], "#bed8ef", "Side"),
        (q, b, low.depth[1], high.depth[0], "#ffdec6", "Crossing\nnot built"),
        (a, b, high.depth[1], t, "#ffdec6", ""),
    ]:
        ax.add_patch(
            mpatches.Rectangle(
                (float(y0), float(z0)),
                float(y1 - y0),
                float(z1 - z0),
                facecolor=color,
                edgecolor="white",
            )
        )
        ax.text(
            float(y0 + y1) / 2,
            float(z0 + z1) / 2,
            label,
            ha="center",
            va="center",
            color="#153955",
            fontsize=9,
        )
    ax.set(
        xlim=(float(a), float(b)),
        ylim=(float(z), float(t)),
        aspect="equal",
        xlabel="y (mm)",
        ylabel="z (mm)",
    )
    ax.spines[:].set_visible(False)


def main():
    args = fixture()
    low, high, front = bands(*args)
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.8), layout="constrained")
    ax, b, c, d = axes.ravel()
    overview(ax, args[0], low, high, front)
    ax.set_title("Stock bands (not a material section)")
    grid(b, low.section)
    b.set_title("Through opening · lower and upper bands")
    b.set_ylabel("y (mm)")
    grid(c, front.section)
    c.set_title("Side opening · entry band")
    c.set_ylabel("z (mm)")
    grid(d, front.section)
    wall = np.array([p[0] for s in front.section.strips for p in s], float)
    x, y = wall[wall[:, 0].argmax()]
    r = np.ptp(wall[:, 1]) / 3
    d.set(
        xlim=(x - r, x + r),
        ylim=(y - r * 0.74, y + r * 0.74),
        ylabel="z (mm)",
        title="Side opening · right end",
    )
    fig.suptitle(
        "Fitted cubic layers from the original sketches", fontsize=16, color="#153955"
    )
    fig.supxlabel(
        "Green: first layer     •     Blue: transition to stock     •     Orange dots: original sketch joins",
        fontsize=10,
    )
    fig.savefig(
        Path(__file__).resolve().parents[3] / "docs/capabilities/wall-collar.png",
        dpi=165,
    )


if __name__ == "__main__":
    main()
