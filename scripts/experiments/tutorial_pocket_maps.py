"""Recompute all three stress fields on the retained pocket section."""

from pathlib import Path
import sys
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from tutorial_pocket_section import grid, iga, fem


def plot(
    a,
    b,
    c,
    output,
    automatic="IGA C¹ · 5,280 free DOFs",
    reference="P2 FEM · 56,706 free DOFs",
    first="IGA C⁰ · 21,912 free DOFs",
    labels=("C⁰", "Automatic C¹"),
):
    if not np.array_equal(np.isfinite(a), np.isfinite(b)):
        raise ValueError("Continuity changed the sampled material domain")
    common = np.isfinite(a) & np.isfinite(c)
    print("Shared pixels", common.sum())
    ink = "#153d37"
    plt.rcParams.update(
        {
            "text.color": ink,
            "axes.labelcolor": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "axes.edgecolor": "#92aea6",
            "font.size": 12,
        }
    )
    fig = plt.figure(figsize=(14, 11.8), facecolor="#fffdfa")
    diverge = LinearSegmentedColormap.from_list(
        "signed", ["#174a9e", "#faf7ec", "#b52d12"]
    )
    for row, (names, fields) in enumerate(
        [
            (
                [first, automatic, reference],
                [a, b, c],
            ),
            (
                [
                    f"{labels[0]} − FEM",
                    f"{labels[1]} − FEM",
                    f"{labels[1]} − {labels[0]}",
                ],
                [a - c, b - c, b - a],
            ),
        ]
    ):
        for i, (name, field) in enumerate(zip(names, fields)):
            if row:
                print(
                    name,
                    "absolute median, p95, max",
                    np.percentile(abs(field[common]), [50, 95, 100]),
                )
            ax = fig.add_axes(
                [0.051 + i * 0.326, 0.632 - row * 0.505, 0.286, 0.306],
                facecolor="#e2ece9",
            )
            image = ax.imshow(
                np.where(common, field, np.nan) if row else field,
                origin="lower",
                extent=[0, 8, 0, 7.2],
                interpolation="nearest",
                cmap=diverge if row else "viridis",
                vmin=-0.2 if row else 0,
                vmax=0.2 if row else 2,
            )
            ax.set_title(name, color=ink, weight="bold", pad=12)
            ax.set_xticks(range(0, 9, 2))
            ax.set_yticks([0, 2, 4, 6, 7.2])
            ax.set_xlabel("y (mm)", labelpad=1)
            if i == 0:
                ax.set_ylabel("z (mm)")
            for color, width in (("white", 3), (ink, 1.4)):
                ax.plot(3, 2.7, "o", ms=9, mfc="none", mec=color, mew=width)
        cb = fig.colorbar(
            image,
            cax=fig.add_axes([0.19, 0.565 - row * 0.505, 0.66, 0.014]),
            orientation="horizontal",
            extend="both" if row else "max",
            ticks=np.linspace(-0.2, 0.2, 9) if row else np.linspace(0, 2, 9),
        )
        cb.set_label(
            "Signed difference (MPa)    ·    Blue: lower    /    Red: higher"
            if row
            else "von Mises stress (MPa)    ·    x = 4 mm",
            labelpad=3,
        )
    fig.savefig(output, dpi=180, bbox_inches="tight", pad_inches=0.2)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    y, _, points = grid()
    plot(
        iga(folder, points).reshape(y.shape),
        iga(folder, points, "selective-2/result.json").reshape(y.shape),
        fem(folder, points).reshape(y.shape),
        sys.argv[2],
    )
