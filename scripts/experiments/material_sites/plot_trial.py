"""Plot the raw stress profiles from the archived field comparisons."""

from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from readback import von_mises


def main(folder):
    z = np.load(
        Path(__file__).resolve().parents[3]
        / "docs/results/opening-bevel-fit/stresses.npz"
    )
    new = np.load(folder / "chord/stresses.npz")["8"]
    fine = np.load(folder / "fine/stresses.npz")["6"]
    coarse = np.load(folder / "stresses.npz")["6"]
    fields = [z["P5"], z["matched-rail-smooth8"], new, coarse, fine, z["q8"]]
    names = [
        "FEM P5",
        "Native fitted",
        "Repaired fitted",
        "Material MLS · pilot",
        "Material MLS · fine",
        "Immersed THB",
    ]
    colors = ["#142b46", "#998394", "#D05A1D", "#8594AC", "#027E6D", "#7246AF"]
    fig, axes = plt.subplots(2, 2, figsize=(13, 7), layout="constrained")
    for i, section in enumerate("AB"):
        x = z["xyz"][i, 0]
        arc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(x, axis=0), axis=1))]
        y = [von_mises(f[i, 0]) for f in fields]
        axis = axes[i, 0]
        for k in (1, 2, 0):
            axis.plot(
                arc,
                y[k],
                color=colors[k],
                lw=1.6,
                label=names[k],
                ls="--" if k == 1 else "-",
            )
        axis.set(
            xlabel="Arc length along probe (mm)", xlim=(0, arc[-1]), ylim=(0, None)
        )
        axis.set_title(f"Section {section}   /   Fitted rational fields", loc="left")
        a = axes[i, 1]
        peak = arc[np.argmax(y[0])]
        period = arc[-1] + np.linalg.norm(x[0] - x[-1])
        d = (arc - peak + period / 2) % period - period / 2
        ids = np.argsort(d)
        for k in (0, 3, 4, 5):
            a.plot(
                d[ids],
                y[k][ids],
                color=colors[k],
                lw=1.7,
                label=names[k],
                ls="--" if k in (3, 5) else "-",
            )
        a.set(
            xlabel="Signed arc distance to the FEM maximum (mm)",
            xlim=(-4, 4),
            ylim=(0, None),
        )
        a.set_title(
            f"Section {section}   /   Physical fields near FEM peak", loc="left"
        )
        for a in axes[i]:
            a.set_ylabel("von Mises (MPa)")
            a.grid(alpha=0.22)
            if i == 0:
                a.legend(fontsize=8, frameon=False)
    fig.suptitle(
        "Crossed spline cuts   /   R2 round + 0.25 mm bevel   /   raw stresses at 0.5 mm",
        fontweight="bold",
    )
    fig.savefig(folder / "profiles.png", dpi=145)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
