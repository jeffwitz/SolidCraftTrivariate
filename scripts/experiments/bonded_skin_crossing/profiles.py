"""Post-score local plots on the original physical probes, not interpolated stresses."""

import matplotlib.pyplot as plt
import numpy as np
from observe import design, Sleeve, projections
from material_intervals import REF


def main():
    z = np.load("stresses.npz")
    x = np.load(REF / "stresses.npz")["xyz"]
    curves = {}
    for tag in ["bulk9", "band9", "coarse", "fine"]:
        lam = np.linalg.eigvalsh(z[tag])
        curves[tag] = (
            1e3 * np.linalg.norm(lam - np.roll(lam, 1, axis=-1), axis=-1) / np.sqrt(2)
        )
    d, _, _ = design()
    p = x.reshape(-1, 3) - d.origin
    inside = np.zeros(len(p), bool)
    for clear in (False, True):
        inside[projections(Sleeve(d, clear), p)[0]] = True
    inside = inside.reshape(x.shape[:-1])
    fig, axes = plt.subplots(2, 2, figsize=(12, 7), sharex=True, sharey="col")
    for (i, j), ax in np.ndenumerate(axes):
        pts = x[i, j]
        lft = pts[:, 0].argmin()
        order = np.roll(np.arange(len(pts)), -lft)
        # Put the two turns near the 1/4 and 3/4 marks; no values interpolated.
        pos = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts[order], axis=0), axis=1))]
        length = pos[-1] + np.linalg.norm(pts[order[-1]] - pts[order[0]])
        pos = (pos + length / 4) % length
        idx = np.argsort(pos)
        pos = pos[idx]
        order = order[idx]
        active = inside[i, j][order]
        for group in np.split(
            np.arange(len(active)), np.flatnonzero(active[1:] != active[:-1]) + 1
        ):
            if active[group[0]]:
                ax.axvspan(pos[group[0]], pos[group[-1]], color="#e0f3ed")
        styles = [
            ("bulk9", "Bulk Q2", "#b75a1b", "--"),
            ("band9", "Bonded hybrid", "#007653", "-"),
            ("coarse", "FEM coarse", "#967ec4", ":"),
            ("fine", "FEM fine", "#152c55", "-"),
        ]
        for tag, label, color, style in styles:
            y = curves[tag][i, j]
            ax.plot(pos, y[order], style, lw=1.6, color=color, label=label)
            if tag in ("band9", "fine"):
                ax.scatter(
                    pos[y[order].argmax()],
                    y.max(),
                    color=color,
                    s=28,
                    zorder=6,
                    edgecolor="white",
                    linewidth=0.5,
                )
        for a in [True, False]:
            m = inside[i, j] == a
            truth = curves["fine"][i, j, m]
            print(
                "AB"[i],
                j,
                "overlap" if a else "outside",
                m.sum(),
                *[
                    np.linalg.norm(curves[k][i, j, m] - truth) / np.linalg.norm(truth)
                    for k in ["bulk9", "band9"]
                ],
            )
        ax.grid(alpha=0.2)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlim(0, 100)
        if not i:
            ax.set_title(["Skin   /   0.5 mm", "Core   /   1 mm"][j], weight="bold")
        if i:
            ax.set_xlabel("Distance around the opening (mm)")
        if not j:
            ax.set_ylabel("AB"[i] + "   |   von Mises (kPa)")
    fig.suptitle(
        "Same prescribed travel   /   shaded: regions with added spline functions",
        weight="bold",
        y=0.975,
    )
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        loc="upper center",
        bbox_to_anchor=(0.5, 0.943),
        ncols=4,
        frameon=False,
    )
    fig.subplots_adjust(
        left=0.085, right=0.98, top=0.82, bottom=0.1, hspace=0.17, wspace=0.12
    )
    fig.savefig("profiles.png", dpi=180)
    fig.savefig("profiles.pdf")


if __name__ == "__main__":
    main()
