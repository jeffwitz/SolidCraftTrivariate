"""Post-score diagnosis: retain all points in the official traction gate."""

import numpy as np
import matplotlib.pyplot as plt
from observe import design, axes, Sleeve, tractions


def main():
    d, _, _ = design()
    s = list(axes(d))
    dims = [len(a.c) for a in s]
    n = int(np.prod(dims))
    v = np.load("band9.npy").reshape(-1, 3)
    net = v[:n].reshape(*dims, 3)
    v = v[n:]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), layout="constrained")
    for i, clear in enumerate([False, True]):
        b = Sleeve(d, clear)
        c = v[: b.n].reshape(-1, b.shape[-1], 3)
        v = v[b.n :]
        x, y, w, g, m, a, h = tractions(b, s, net, c, True)
        # One knot span on each side of each artificial zero-jet condition.
        axial = (y < b.y0 + (b.y1 - b.y0) / (b.shape[-1] + 1)) | (
            y > b.y1 - (b.y1 - b.y0) / (b.shape[-1] + 1)
        )
        port = (x < 1 / 32) | (x > 31 / 32) | (abs(x - 0.5) < 1 / 32)
        for name, ids in [
            ("axial", axial),
            ("ports", port),
            ("union", axial | port),
            ("other", ~(axial | port)),
        ]:
            print(
                clear,
                name,
                "area fraction",
                w[ids].sum() / w.sum(),
                "squared jump share",
                w[ids] @ (g[ids] ** 2) / (w @ (g**2)),
                "ratio",
                np.sqrt((w[ids] @ (g[ids] ** 2)) / (w[ids] @ (m[ids] ** 2))),
            )
        image = ax[i].pcolormesh(
            a,
            y[: len(h)],
            1e3 * g.reshape(len(a), len(h)).T,
            cmap="magma",
            vmin=0,
            vmax=42,
            shading="nearest",
        )
        ax[i].set(
            xlim=(0, 1),
            ylim=(b.y0, b.y1),
            xlabel="Angular coordinate u",
            ylabel="Depth from entrance (mm)",
            title=["Left sleeve", "Right sleeve"][i],
        )
        ax[i].axvline(0.5, color="cyan", ls="--", lw=0.8)
    fig.colorbar(image, ax=ax, label="Traction gap (kPa)")
    fig.suptitle(
        "Skin–core interface   /   hybrid q9   /   dashed line: sketch join",
        weight="bold",
    )
    fig.savefig("bond.png", dpi=180)


if __name__ == "__main__":
    main()
