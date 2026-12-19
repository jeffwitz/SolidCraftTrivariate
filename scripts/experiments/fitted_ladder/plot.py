"""Direct station samples on the two primary lines. No reconstructed stress."""

from pathlib import Path
import sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from elasticity import vm


def draw(folder):
    with np.load(folder / "bridge-graded.npz") as data:
        x = data["xyz"][:, 0]
        curves = [
            ("FEM P5", vm(data["reference"][:, 0]), "#132f51", "-"),
            ("Fitted 66, graded", vm(data["bridge-graded-4-9"][:, 0]), "#c94e14", "-"),
        ]
    with np.load(folder / "fan-graded.npz") as data:
        np.testing.assert_array_equal(x, data["xyz"][:, 0])
        curves.append(
            ("Fitted 54, graded", vm(data["fan-graded-4-9"][:, 0]), "#008378", "--")
        )
    fig, axes = plt.subplots(2, 2, figsize=(10, 5.9), sharey=True)
    for i, ax in enumerate(axes):
        # Cyclic station order: centre each window on its extremum in x.
        for j, extreme in enumerate((np.argmin, np.argmax)):
            a = ax[j]
            ix = (extreme(x[i, :, 0]) + np.arange(-100, 101)) % len(x[i])
            s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(x[i, ix], axis=0), axis=1))]
            s -= s[100]
            for label, y, col, style in curves:
                a.plot(
                    s,
                    y[i, ix],
                    style,
                    color=col,
                    label=label,
                    lw=2 if style == "-" else 1.6,
                )
            if i == 0:
                a.set_title(["Left tip", "Right tip"][j], weight="bold")
            if j == 0:
                a.set_ylabel("Section " + ("AB"[i]) + "  •  von Mises (MPa)")
            a.grid(alpha=0.22)
            a.spines[["top", "right"]].set_visible(False)
    fig.supxlabel(
        "Signed distance along the 0.5 mm probe line from the local x extremum (mm)",
        fontsize=10,
    )
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        loc="upper center",
        ncols=3,
        frameon=False,
    )
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    fig.savefig(folder / "tips.png", dpi=165)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
