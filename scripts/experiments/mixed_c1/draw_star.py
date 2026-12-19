"""Section of the two compact transmission modes; not a stress plot."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from replay_star import inputs
from star import Star
from turn_elastic import polynomials


def draw(mesh, path):
    fig, ax = plt.subplots(1, 2, figsize=(10, 6.6), layout="constrained", sharey=True)
    fig.suptitle(
        "Compact modes crossing two different attachments", weight="bold", fontsize=15
    )
    # X is beyond the new cut. The lower collar can be swept in x:
    # its whole YZ rectangle is independent of the interior axial split.
    X = (1 + float(mesh.alpha)) / 2
    width, height = np.linalg.norm(mesh.frame.astype(float), axis=1)[1:]
    v, w = np.meshgrid(*[np.linspace(0, 1, 121)] * 2)
    pts = np.stack([X + 0 * v, v, w], axis=-1).reshape(-1, 3)
    charts = []
    for r, k in [("foot", 0), ("core", 0), ("core", 1), ("rim", 0), ("rim", 1)]:
        key = (r, 1, k)
        q = polynomials(mesh.maps[key], float)(pts)[:, 0]
        P = q[:, :3] / q[:, 3:]
        P[:, 0] = X
        Y, Z = (P[:, 1:] * [width, height]).T.reshape(2, *v.shape)
        vals = polynomials([mesh.columns[i][key] for i in (-4, -2)], float)(P)[
            :, 0
        ].T.reshape(2, *v.shape)
        charts.append((Y, Z, vals))
    for j, title in enumerate(["Core and underlying strip", "Core and fillet collar"]):
        a = ax[j]
        a.set_title(title, fontsize=12)
        peak = max(f[j].max() for _, _, f in charts)
        for Y, Z, f in charts:
            im = a.pcolormesh(
                Y, Z, f[j] / peak, cmap="viridis", vmin=0, vmax=1, shading="gouraud"
            )
            for i in (0, -1):
                a.plot(Y[i], Z[i], lw=0.7, c="white")
                a.plot(Y[:, i], Z[:, i], lw=0.7, c="white")
        a.plot(
            [0, width] if not j else [width, width],
            [0, 0] if not j else [0, height],
            color="#ff792c",
            lw=2.2,
            label="Crossed interface",
        )
        a.plot(
            Y[-1, -1],
            Z[-1, -1],
            marker="o",
            ms=7,
            mec="black",
            mfc="white",
            label="Contact rail",
        )
        a.set(aspect="equal", xlabel="Local Y (mm)")
        a.legend(loc="lower right", fontsize=8)
    ax[0].set_ylabel("Local Z (mm)")
    fig.colorbar(
        im,
        ax=ax,
        orientation="horizontal",
        shrink=0.75,
        aspect=40,
        label="Mode value relative to its section maximum (not stress)",
    )
    fig.savefig(path, dpi=140)


if __name__ == "__main__":
    body, cells, _ = inputs(Path(sys.argv[1]))
    draw(Star(body, cells, 16), sys.argv[2])
