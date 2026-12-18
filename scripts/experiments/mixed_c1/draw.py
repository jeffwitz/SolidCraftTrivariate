"""Section and physical gradient of one exactly represented piecewise field."""

import sys

import matplotlib.pyplot as plt
import numpy as np
from chart import POS_Y, POS_Z, QQ, Chart, Recipe, at, axes, x, y, z


def main(path):
    chart = Chart(
        Recipe(
            QQ(1, 2),
            1,
            1,
            (0, 0, 0),
            ((1, 0, 0), (0, 1, 0), (0, 0, 1)),
            (1, 1, 1),
            (QQ(1, 8), QQ(-1, 16), QQ(-1, 16)),
            QQ(1, 8),
            -2,
            -1,
        )
    )
    pieces = {
        c: z + x / 4 + (z**2 if c in POS_Z else 0) + (2 * y**2 if c in POS_Y else 0)
        for c in chart.frames
    }
    controls = chart.represent(pieces)
    fig = plt.figure(figsize=(11, 4.7), layout="constrained")
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.45])
    a = fig.add_subplot(gs[:, 0])
    b = fig.add_subplot(gs[0, 1])
    d = fig.add_subplot(gs[1, 1])
    colors = ["#295d8b", "#008472", "#b64618"]
    a.set_title("Shared plane y = 0  /  macro coordinates", loc="left")
    for tri, label in zip(
        ("near", "far", "cap"), ("Tet 1 / hex", "Tet 2 / hex", "Tet 3 / prism")
    ):
        pts = np.array(chart.frames[tri][:3], float)[:, [0, 2]]
        a.fill(*pts.T, fc="#d8edf8" if tri != "cap" else "#d3f0e2", ec="#173553", lw=2)
        a.text(*pts.mean(0), label, ha="center", fontsize=10)
    a.text(
        0.5, 0.02, "common edge", va="bottom", ha="center", fontsize=9, color="#9d3e18"
    )
    a.plot([0, 1], [0, 0], lw=3, c=colors[2])
    a.set(aspect="equal", xlabel="x", ylabel="z", xlim=(-0.28, 1.28), ylim=(-1.1, 1.1))
    a.set_xticks([0, 1])
    a.set_yticks([-1, 0, 1])
    a.spines[:].set_visible(False)
    for i, (cell, left, right) in enumerate(
        [("hex", -45, 0), ("prism", 0, 25), ("cap", 25, 49)]
    ):
        num = sum(v * controls[k] for k, v in chart.numerators(cell).items())
        assert num == pieces[cell]
        # Parametric numerators -> derivatives -> physical gradient.
        values = []
        for j in range(left, right + 1):
            s = QQ(j, 100)
            point = (QQ(8, 25), s - QQ(1, 4), s)

            def value(f):
                return at(f, point)

            def grad(f, w):
                return [
                    float(
                        (value(f.diff(k)) * value(w) - value(f) * value(w.diff(k)))
                        / value(w) ** 2
                    )
                    for k in axes
                ]

            jac = [grad(v, chart.w) for v in chart.num[cell]]
            g = np.linalg.solve(np.array(jac).T, grad(num, chart.den))
            values.append([float(s), float(value(num) / value(chart.den)), g[2]])
        s, u, v = np.array(values).T
        for ax, t in ((b, u), (d, v)):
            ax.plot(s, t, c=colors[i], lw=2.7)
            if i:
                ax.axvline(s[0], c="#80919b", lw=1, ls="--")
        b.text(
            (s[0] + s[-1]) / 2,
            1.02,
            ["Hex", "Prism", "Tet 3"][i],
            transform=b.get_xaxis_transform(),
            ha="center",
            color=colors[i],
            weight="bold",
        )
    for ax in (b, d):
        ax.grid(alpha=0.15)
        ax.set_xlim(-0.45, 0.49)
    b.set_ylabel("Scalar field")
    d.set(
        ylabel="Physical derivative ∂u/∂Z",
        xlabel="Path parameter   s   (x = 0.32, y = s − 0.25, z = s)",
    )
    fig.suptitle(
        "Mixed rational macro-chart  /  shared first derivatives, independent curvature",
        fontweight="bold",
    )
    fig.savefig(path, dpi=160)


if __name__ == "__main__":
    main(sys.argv[1])
