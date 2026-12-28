"""Cross sections and measured wall error. Frozen points only."""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": "#122636",
        "axes.labelcolor": "#122636",
        "axes.edgecolor": "#89929c",
    }
)
fig = plt.figure(figsize=(11.8, 5.6))
gs = fig.add_gridspec(
    2,
    2,
    left=0.065,
    right=0.97,
    bottom=0.18,
    top=0.76,
    width_ratios=[1, 1.8],
    hspace=0.45,
    wspace=0.31,
)
fig.text(
    0.065,
    0.90,
    "Congés concaves   /   Écart de contrainte sur la paroi partagée",
    fontsize=17,
    weight="bold",
)
fig.text(
    0.065,
    0.83,
    "Rayon de 2 mm   •   Base encastrée   •   Pression sur la face haute   •   Maillage fin, 36 subdivisions progressives",
    fontsize=11,
)
t = np.linspace(0, np.pi / 2, 120)
for i, (name, col) in enumerate(
    [
        ("Marche · pression variable", "#bd502d"),
        ("Poche borgne · pression uniforme", "#006e68"),
    ]
):
    ax = fig.add_subplot(gs[i, 0])
    x = 12 - 2 * np.cos(t)
    z = 7 - 2 * np.sin(t)
    ax.set_title(name, loc="left", color=col, fontsize=11)
    if i:
        x = 20 - x
    a, b = (15, 0) if i else (5, 16)
    ax.fill(
        np.r_[a, a, 10, x, b, b],
        np.r_[0, 11, 11, z, 5, 0],
        color="#e4eef3",
        ec="#26465e",
        lw=1.5,
    )
    ax.plot([a, b], [0, 0], c="#143955", lw=3)
    ax.plot([10, 10], [0, 7], ls="--", c="#758595")
    ax.plot([10, 10], [6, 7], lw=4, c=col)
    ax.scatter([10], [7], s=28, c=col, zorder=5)
    for j in np.linspace(a, 10, 7)[1:-1]:
        ax.arrow(
            j,
            13,
            0,
            -1.7,
            width=0.055,
            head_width=0.35,
            color=col,
            length_includes_head=True,
        )
    ax.set(aspect="equal", xlim=(-1, 17), ylim=(-0.5, 13.3))
    ax.axis("off")
bx = fig.add_subplot(gs[:, 1])
for c, lab, col in [
    ("vary", "Marche · pression variable", "#bd502d"),
    ("pocket", "Poche · pression uniforme", "#006e68"),
]:
    d, e, _ = np.loadtxt(c + "-36-6.wall.csv", delimiter=",").T
    bx.plot(d, e, lw=1.6, c=col, label=lab)
    k = e.argmax()
    bx.scatter([d[k]], [e[k]], c=col, s=33, zorder=5)
    bx.annotate(
        f"{e[k]:.2f} %".replace(".", ","),
        (d[k], e[k]),
        xytext=(-78, -29 if c == "vary" else -56),
        textcoords="offset points",
        arrowprops=dict(arrowstyle="-", color=col),
        color=col,
        weight="bold",
    )
bx.axhline(5, ls="--", c="#455571")
bx.text(0.000006, 5.1, "Seuil de 5 %")
bx.set(
    xscale="log",
    xlabel="Distance au contact (mm)",
    ylabel="Écart maximal (% du pic FEM)",
    xlim=(0.000004, 1),
    ylim=(0, 5.7),
)
bx.grid(axis="y", alpha=0.14)
bx.legend(frameon=False, loc="lower left", fontsize=10)
fig.text(
    0.065,
    0.043,
    "Côté congé, maximum sur les six composantes et les stations longitudinales. Les deux pics se situent à 0,0247 mm du contact.",
    fontsize=10,
)
fig.savefig("rails.png", dpi=165)
