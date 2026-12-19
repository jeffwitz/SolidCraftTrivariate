"""Raw platen probes, end zooms and full-profile errors against free counts."""

import json
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from material_intervals import REF
from readback import vm


def main():
    p = np.load(REF / "stresses.npz")["xyz"]
    old = np.load(REF.parent / "dirichlet-crossing/stresses.npz")
    raw = np.load("stresses.npz")
    metrics = json.loads(Path("metrics.json").read_text())
    sol = metrics["solves"]
    fig, ax = plt.subplots(2, 2, figsize=(11, 6.6), sharex=True, sharey=True)
    styles = [
        (old["Uoffset9"], "Offset, original grid", "#bb7438", "--"),
        (raw["bulkYq9"], "THB + depth", "#935797", ":"),
        (raw["offsetYq9"], "THB + depth + offsets", "#008374", "-"),
        (old["Uref"], "FEM, same travel", "#152f58", "--"),
    ]
    for i, axes in enumerate(ax):
        x = p[i, 0]
        arc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(x, axis=0), axis=-1))]
        total = arc[-1] + np.linalg.norm(x[-1] - x[0])
        for k, a in enumerate(axes):
            at = (x[:, 0].argmin(), x[:, 0].argmax())[k]
            s = (arc - arc[at] + total / 2) % total - total / 2
            ids = s.argsort()[abs(np.sort(s)) <= 2.2]
            for field, label, color, ls in styles:
                value = vm(field[i, 0])[ids]
                a.plot(s[ids], value, ls, color=color, label=label, lw=2)
                j = value.argmax()
                a.scatter(
                    s[ids[j]],
                    value[j],
                    s=22,
                    color=color,
                    edgecolor="white",
                    linewidth=0.5,
                    zorder=5,
                )
            if i == 0:
                a.set_title(["Left turn", "Right turn"][k], loc="left", weight="bold")
            if k == 0:
                a.set_ylabel("AB"[i] + "   |   von Mises (MPa)")
            a.set_xlim(-2, 2)
            a.grid(alpha=0.2)
    fig.suptitle(
        "Homogeneous crossing   /   0.5 mm from wall   /   raw stresses",
        weight="bold",
        size=15,
    )
    fig.legend(
        *ax[0, 0].get_legend_handles_labels(),
        ncols=4,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.94),
        frameon=False,
    )
    fig.supxlabel("Distance along probe line from X extremum (mm)", y=0.025)
    fig.subplots_adjust(left=0.085, right=0.97, top=0.81, bottom=0.13, hspace=0.16)
    save(fig, "profiles")
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.6))
    for i, a in enumerate(axes):
        for arm, label, color in [
            ("bulk", "Immersed", "#935797"),
            ("offset", "Immersed + offset bands", "#008374"),
        ]:
            runs = [sol[f"{arm}{k}q9"] for k in "0123Y"]
            x = [r["free"] / 1000 for r in runs]
            y = [
                100 * (r["profiles"][2 * i]["vm"] if i < 2 else r["reaction_error"])
                for r in runs
            ]
            a.plot(x[:-1], y[:-1], "-o", label=label, color=color, lw=2)
            a.plot(x[2::2], y[2::2], ls=":", color=color)
            a.scatter(x[-1], y[-1], marker="D", color=color)
        if i == 2:
            a.axhline(1, lw=1, color="#263756", ls="--")
        a.set_title(["A at 0.5 mm", "B at 0.5 mm", "Reaction"][i], weight="bold")
        a.grid(alpha=0.2)
        a.set_xlabel("Free components (thousands)")
    axes[0].set_ylabel("Relative error vs FEM (%)")
    fig.suptitle(
        "Transverse refinement 0–3  •  diamonds: depth adaptation from level 2",
        size=14,
        weight="bold",
    )
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="upper center",
        bbox_to_anchor=(0.5, 0.92),
        ncols=2,
        frameon=False,
    )
    fig.subplots_adjust(top=0.73, bottom=0.15, left=0.075, right=0.985, wspace=0.25)
    save(fig, "ladder")


def save(fig, stem):
    fig.savefig(stem + ".png", dpi=165)
    fig.savefig(stem + ".pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
