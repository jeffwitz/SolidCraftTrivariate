"""Zoom the raw primary lines, centred by geometry rather than by stress."""

import matplotlib.pyplot as plt
import numpy as np
from readback import data
from material_intervals import inputs
from bands import Band
from read_field import inverse


def main():
    x, fields = data()
    d, _ = inputs()
    fig, ax = plt.subplots(2, 2, figsize=(11, 6.6), sharex=True, sharey=True)
    styles = [
        ("bulk9", "Bulk only", "#a85a20", "--"),
        ("offset9", "Bulk + fitted bands", "#008771", "-"),
        ("P5", "FEM P5", "#182c51", "-"),
        ("q8", "Immersed THB", "#8c76bc", ":"),
    ]
    for i in [0, 1]:
        p = x[i, 0]
        s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
        total = s[-1] + np.linalg.norm(p[-1] - p[0])
        for side, center in enumerate([p[:, 0].argmin(), p[:, 0].argmax()]):
            b = Band(d, side)
            a = ax[i, side]
            ab = (s - s[center] + total / 2) % total - total / 2
            ids = ab.argsort()
            ids = ids[abs(ab[ids]) < 4.2]
            uv, ok = inverse(b, p[ids][:, [0, 2]])
            for k, label, color, ls in styles:
                y = fields[k][i, 0]
                a.plot(ab[ids], y[ids], ls, color=color, lw=2, label=label)
                j = ids[y[ids].argmax()]
                if k in ["P5", "offset9"]:
                    print(i, k, side, j, y[j], uv[ids == j])
                    a.scatter(
                        ab[j], y[j], s=35, color=color, zorder=6, edgecolor="white"
                    )
            u = uv[ok, 0]
            order = u.argsort()
            if u.min() < 0.5 < u.max():
                crease = np.interp(0.5, u[order], ab[ids][ok][order])
                a.axvline(crease, color="#808595", lw=1, ls="-.")
                if not i:
                    a.text(
                        crease + 0.09, 2.4, "sketch join", fontsize=9, color="#4f5665"
                    )
            a.set_xlim(-4, 4)
            a.set_ylim(1.7, 7.7)
            a.grid(alpha=0.18)
            a.spines[["right", "top"]].set_visible(False)
            if i == 0:
                a.set_title(
                    ["Left turn", "Right turn"][side], weight="bold", loc="left"
                )
            if not side:
                a.set_ylabel(f"{'AB'[i]}   |   von Mises (MPa)", weight="bold")
    fig.suptitle(
        "Crossing   /   0.5 mm from the lateral wall",
        fontsize=16,
        weight="bold",
        y=0.985,
    )
    fig.legend(
        *ax[0, 0].get_legend_handles_labels(),
        loc="upper center",
        ncols=4,
        bbox_to_anchor=(0.5, 0.945),
        frameon=False,
    )
    fig.supxlabel(
        "Signed distance along the probe line from each X extremum (mm)",
        fontsize=11,
        y=0.025,
    )
    fig.subplots_adjust(
        left=0.085, right=0.97, bottom=0.125, top=0.81, hspace=0.17, wspace=0.10
    )
    fig.savefig("profiles.png", dpi=180)
    fig.savefig("profiles.pdf")


if __name__ == "__main__":
    main()
