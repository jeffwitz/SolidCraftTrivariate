"""Raw half-mm profiles, with a separate detail panel for the immersed control."""

import matplotlib.pyplot as plt
import numpy as np
from check import vm


def main():
    z = np.load("stresses.npz")
    fig, ax = plt.subplots(2, 2, figsize=(12, 7), layout="constrained")
    colors = ["#142b46", "#bc5527", "#8043a4", "#078561"]
    labels = ["FEM P5", "Fitted polynomial Q2", "Fitted rational q8", "Immersed THB q8"]
    tags = ["P5", "fitted", "matched-rail-smooth8", "q8"]
    for i, section in enumerate("AB"):
        x = z["xyz"][i, 0]
        arc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(x, axis=0), axis=1))]
        curves = [vm(z[t][i, 0]) for t in tags]
        for j, axis in enumerate(ax[i]):
            for k in [1, 2, 0, 3] if j == 0 else [0, 3]:
                axis.plot(
                    arc,
                    curves[k],
                    color=colors[k],
                    lw=1.6,
                    ls="--" if k == 3 else "-",
                    label=labels[k],
                )
            if j:
                peak = arc[np.argmax(curves[0])]
                # Plot circular neighbours together at the profile seam.
                period = arc[-1] + np.linalg.norm(x[0] - x[-1])
                delta = (arc - peak + period / 2) % period - period / 2
                ids = np.argsort(delta)
                for line, k in zip(axis.lines, [0, 3]):
                    line.set_data(delta[ids], curves[k][ids])
                axis.set_xlim(-4, 4)
                axis.set_ylim(0, 1.1 * max(curves[0].max(), curves[3].max()))
                axis.set_xlabel("Distance along probe line from FEM peak (mm)")
            else:
                axis.set_xlim(0, arc[-1])
                axis.set_ylim(bottom=0)
                axis.set_xlabel("Distance along probe line (mm)")
            axis.set_ylabel("von Mises (MPa)")
            axis.set_title(
                f"Section {section}  |  "
                + ("all stations" if not j else "FEM vs immersed, peak detail"),
                loc="left",
            )
            axis.grid(alpha=0.22)
            if i == 0:
                axis.legend(frameon=False, fontsize=8)
    fig.suptitle(
        "Crossed spline cuts  /  R2 perimeter + 0.25 mm opening bevel  /  0.5 mm probes",
        fontweight="bold",
    )
    fig.savefig("profiles.png", dpi=155)


if __name__ == "__main__":
    main()
