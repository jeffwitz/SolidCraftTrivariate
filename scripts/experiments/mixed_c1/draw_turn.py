"""Local physical maps and the compact cross-face mode, not a loaded CAD solve."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

from replay_turn import replay
from turn import space
from turn_elastic import polynomials


def draw(t, a, path):
    fig, ax = plt.subplots(1, 3, figsize=(11, 7), layout="constrained", sharey=True)
    width, height, _ = np.linalg.norm(np.array(t.triad, float), axis=1)
    fig.suptitle(
        "Spline opening   /   local section through the material turn",
        fontsize=15,
        weight="bold",
    )
    modes = space(t, a, "compact")
    for i, axis in enumerate(ax):
        maps = t.maps(None if i == 0 else a)
        axis.set_title(
            ["Original partition", "Oblique partition", "Transmitted mode"][i],
            fontsize=12,
            weight="bold",
        )
        for side, chart in enumerate(maps):
            v, u = np.meshgrid(
                np.linspace(0, 1, 145), np.linspace(0, 1, 121), indexing="ij"
            )
            pts = np.stack([u, v, 0 * u + 1], axis=2).reshape(-1, 3)
            q = np.array(polynomials(chart)(pts), float)
            X, Y = (q[:, 0, :2] * [width, height]).T.reshape(2, *u.shape)
            if i < 2:
                c = np.linalg.cond(
                    q[:, 1:] * np.linalg.norm(np.array(t.triad, float), axis=1)
                )
                pc = axis.pcolormesh(
                    X,
                    Y,
                    c.reshape(u.shape),
                    shading="gouraud",
                    norm=LogNorm(1, 1e7),
                    cmap="magma",
                )
                for x, y in [(X[::12].T, Y[::12].T), (X[:, ::12], Y[:, ::12])]:
                    axis.plot(x, y, lw=0.4, color="white", alpha=0.48)
            else:
                c = polynomials([modes[-4][side]])(q[:, 0])[:, 0, 0]
                sc = axis.pcolormesh(
                    X,
                    Y,
                    np.asarray(c.reshape(u.shape), float),
                    shading="gouraud",
                    cmap="viridis",
                    vmin=0,
                    vmax=(1 - float(t.curve[0][0])) ** 4 / 256,
                )
            axis.plot(X[0], Y[0], color="#e85623", lw=2)
            axis.plot(X[:, -1 + side], Y[:, -1 + side], lw=1.6, color="cyan", ls="--")
        axis.set(aspect="equal", xlabel="Local distance (mm)")
    ax[0].set_ylabel("Local distance (mm)")
    fig.colorbar(
        pc,
        ax=ax[:2],
        orientation="horizontal",
        label="Map condition number (sampled, log scale)",
        shrink=0.8,
        aspect=30,
    )
    fig.colorbar(
        sc, ax=ax[2], orientation="horizontal", label="Mode value on cap", shrink=0.9
    )
    fig.savefig(path, dpi=150)


if __name__ == "__main__":
    _, t, a = replay(Path(sys.argv[1]))
    draw(t, a, sys.argv[2])
