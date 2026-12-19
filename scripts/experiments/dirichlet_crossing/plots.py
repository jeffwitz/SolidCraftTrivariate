"""Physical surface displacement and radial checks. Visualization only."""

import numpy as np
import matplotlib.pyplot as plt
from material_intervals import inputs, axes, chart, hit
from ring_oracle import lame, probe, Ring
from target import D


def face():
    d, _ = inputs()
    s = list(axes(d))
    dims = [len(a.c) for a in s]
    n = np.prod(dims)
    x, y = [
        np.linspace(a + d.radius, b - d.radius, count)
        for (a, b), count in zip(d.box[:2], [611, 353])
    ]
    lo, hi = hit(chart(d.bore, [])[0], x)
    mask = (y[:, None] > lo) & (y[:, None] < hi)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.35), layout="constrained", sharey=True)
    extent = [x[0], x[-1], y[0] + d.origin[1], y[-1] + d.origin[1]]
    for i, tag in enumerate(["Moffset9", "Uoffset9"]):
        net = np.load(tag + ".npy").reshape(-1, 3)[:n, 2].reshape(*dims)[:, :, -1]
        v = -1e3 * s[1](y) @ net.T @ s[0](x).T
        v[mask] = np.nan
        print(tag, "range", np.nanmin(v), np.nanmax(v), "grid average", np.nanmean(v))
        if not i:
            limits = [np.nanmin(v), np.nanmax(v)]
        image = ax[i].imshow(
            v,
            origin="lower",
            extent=extent,
            cmap="viridis",
            vmin=limits[0],
            vmax=limits[1],
        )
        if not i:
            ax[i].contour(v, [-1e3 * D], extent=extent, colors="white", linewidths=0.8)
        ax[i].set_title(["Mean travel prescribed", "Uniform vertical travel"][i])
        ax[i].set_xlabel("X (mm)")
    ax[0].set_ylabel("Y (mm)")
    fig.colorbar(image, ax=ax, label="Downward displacement (µm)", shrink=0.8)
    fig.suptitle(
        "Top face   /   hybrid q9   /   same mean travel of %.4f µm" % (-D * 1e3),
        weight="bold",
    )
    fig.savefig("top.png", dpi=180)


def cylinders():
    fields = np.load("rings.npz")
    h = Ring(15.0, 10.0, True)
    oracle = lame(h)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    theta = np.pi / 6
    for k, (a, b) in enumerate([(h.a, np.nextafter(h.c, h.a)), (h.c, h.b)]):
        r = np.linspace(a, b, 200)
        ex = np.array([oracle(z) for z in r]).T
        for tag, color, name, style in [
            ("bulk", "#b45116", "Immersed", "-"),
            ("band", "#008874", "Hybrid", "-"),
            ("", "#1c2953", "Lamé", "--"),
        ]:
            v = (
                probe(h, fields["D9" + tag], r, np.full_like(r, theta))[[0, 2]]
                if tag
                else ex[:2]
            )
            for i, scale in enumerate([1e3, 1.0]):
                ax[i].plot(
                    r,
                    v[i] * scale,
                    style,
                    color=color,
                    lw=2,
                    label=name if not k else None,
                )
    for i, p in enumerate(ax):
        p.axvline(h.c, color="grey", ls=":", lw=1)
        p.set_xlabel("Radius (mm)")
        p.set_ylabel(["Radial displacement (µm)", "Radial stress (MPa)"][i])
        p.grid(alpha=0.2)
    ax[0].legend(frameon=False)
    fig.suptitle(
        "Bonded cylinder   /   10:1 stiffness ratio   /   30° ray", weight="bold"
    )
    fig.savefig("rings.png", dpi=180)


if __name__ == "__main__":
    cylinders()
    face()
