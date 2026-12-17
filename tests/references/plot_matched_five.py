"""Replot stored, unsmoothed stresses without calling the solvers."""

import json
from pathlib import Path
import sys

import numpy as np
from plot_mixed_fem import INK, GREEN, ORANGE, RAMP, plt


def maps(fem, out, data, fields):
    fig, axes = plt.subplots(2, 3, figsize=(15, 6.65))
    fig.subplots_adjust(
        left=0.057, right=0.982, bottom=0.20, top=0.765, wspace=0.10, hspace=0.41
    )
    fig.text(
        0.031,
        0.93,
        "Two integration domains, one displacement space",
        size=21,
        weight="bold",
    )
    fig.text(
        0.031,
        0.876,
        "von Mises stress   /   Crosses mark the largest sampled value on each section. Both immersed fields use the same five THB refinements.",
        color=GREEN,
        size=12,
    )
    heads = [
        ("Tetrahedral FEM", data["reference"]["levels"]["P5"]),
        ("Earlier atlas  ·  622 charts", data["fields"]["earlier16"]),
        ("Mixed atlas  ·  449 pieces", data["fields"]["mixed16"]),
    ]
    for i in range(2):
        d = np.load(fem / f"P5-cut{i}.npz")
        x, z = d["x"], d["z"]
        mask = np.isfinite(fields[0]["maps"][i])
        for j, (ax, a) in enumerate(
            zip(
                axes[i],
                [np.where(mask, d["f"], np.nan), *(f["maps"][i] for f in fields)],
                strict=True,
            )
        ):
            if i == 0:
                title, m = heads[j]
                dofs = m["free_dofs"] if j else m["free"]
                ax.set_title(title, loc="left", weight="bold", size=13, pad=10)
                ax.set_title(
                    f"{dofs:,} DOFs", loc="right", color=GREEN, size=11, pad=10
                )
            im = ax.imshow(
                a,
                extent=[x[0] - 0.025, x[-1] + 0.025, z[0] - 0.025, z[-1] + 0.025],
                origin="lower",
                vmin=0,
                vmax=16,
                cmap=RAMP,
                interpolation="nearest",
            )
            r, c = np.unravel_index(np.nanargmax(a), a.shape)
            for color, width in (("white", 3.5), (INK, 1.5)):
                ax.plot(x[c], z[r], "+", ms=13, mew=width, c=color)
            ax.text(
                0.975,
                0.085,
                f"{a[r, c]:.3f} MPa",
                transform=ax.transAxes,
                ha="right",
                color="white",
                weight="bold",
                size=10,
                bbox=dict(boxstyle="round,pad=.32", edgecolor="none", facecolor=INK),
            )
            ax.set_xticks([-10, 0, 10, 20, 30])
            ax.set_yticks([25, 30, 35, 40])
            if not j:
                ax.set_ylabel(
                    f"Y = {float(d['y']):g} mm\nZ (mm)",
                    weight="bold",
                )
            else:
                ax.set_yticklabels([])
            if i:
                ax.set_xlabel("X (mm)")
            ax.tick_params(length=2, labelsize=9)
    bar = fig.colorbar(
        im,
        cax=fig.add_axes([0.245, 0.071, 0.51, 0.025]),
        orientation="horizontal",
        ticks=np.arange(0, 17, 2),
    )
    bar.outline.set_visible(False)
    fig.text(0.232, 0.074, "MPa", ha="right", weight="bold")
    fig.savefig(out / "matched-five.png", dpi=154)
    plt.close(fig)


def profiles(fem, out, fields):
    p = np.load(fem / "probes.npz")
    s = p["s"]
    ref = np.load(fem / "P5-probes.npy")
    old, new = (f["vm"] for f in fields)
    fig, axes = plt.subplots(
        3,
        2,
        sharex=True,
        figsize=(14, 8.35),
        gridspec_kw={"height_ratios": [2.1, 1, 1]},
    )
    fig.subplots_adjust(
        left=0.086, right=0.974, bottom=0.09, top=0.795, wspace=0.14, hspace=0.2
    )
    fig.text(0.035, 0.937, "Which tip carries the peak?", size=21, weight="bold")
    fig.text(
        0.035,
        0.891,
        "0.5 mm inside the wall   /   2,224 stations per section   /   The lower rows magnify signed differences in MPa.",
        color=GREEN,
        size=12,
    )
    for i in (0, 1):
        a, b, c = axes[:, i]
        x = ref[i, 0]
        u, v = old[i, 0], new[i, 0]
        title = f"Y = {p['xyz'][i, 0, 0, 1]:g} mm"
        a.set_title(title, loc="left", weight="bold", pad=10)
        a.set_title(
            ("Right tip" if p["xyz"][i, 0, x.argmax(), 0] > 10 else "Left tip")
            + "  ·  all three fields",
            loc="right",
            size=11,
            color=GREEN,
            pad=10,
        )
        for ax in (a, b, c):
            ax.set_axisbelow(True)
            ax.set_xlim(0, 89)
            ax.grid(axis="y", color="#d6e0d9")
            ax.axvline(s[x.argmax()], lw=1, ls=":", color=INK)
            ax.tick_params(length=2, labelsize=10)
        a.set_ylim(0, 7.15)
        a.plot(s, u, color=GREEN, lw=3.6, label="Earlier")
        a.plot(s, v, color=ORANGE, lw=1.8, label="Mixed")
        a.plot(s, x, color=INK, lw=1.4, ls="--", label="FEM")
        a.legend(
            loc="upper left",
            bbox_to_anchor=(0.065, 0.96),
            ncol=1,
            frameon=False,
            fontsize=10,
            handlelength=1.6,
            columnspacing=1.35,
        )
        b.set_ylim(-0.112, 0.112)
        b.plot(s, u - x, lw=1.6, color=GREEN)
        b.plot(s, v - x, lw=1.15, color=ORANGE)
        c.set_ylim(-0.009, 0.009)
        c.set_yticks([-0.006, 0, 0.006])
        c.plot(s, v - u, color="#594e8d", lw=1.35)
        c.set_xlabel("Arc length along the opening (mm)")
    for ax, label in zip(
        axes[:, 0], ["von Mises", "Each − FEM", "Mixed − earlier"], strict=True
    ):
        ax.set_ylabel(label + "\n(MPa)", weight="bold", size=10)
    fig.savefig(out / "matched-profiles.png", dpi=154)
    plt.close(fig)


def detail(fem, out, fields):
    fig, axes = plt.subplots(2, 4, figsize=(14, 7.85))
    fig.subplots_adjust(
        left=0.071, right=0.965, bottom=0.15, top=0.795, wspace=0.10, hspace=0.22
    )
    fig.text(0.035, 0.939, "Close to the right tip", size=21, weight="bold")
    fig.text(
        0.035,
        0.887,
        "Same 0.05 mm samples in all panels. White marks excluded points or the opening. The last column uses a finer scale.",
        color=GREEN,
        size=12,
    )
    heads = ["Mixed  ·  449 pieces", "Earlier − FEM", "Mixed − FEM", "Mixed − earlier"]
    for i in range(2):
        d = np.load(fem / f"P5-cut{i}.npz")
        x, z = d["x"], d["z"]
        a, b = (f["maps"][i] for f in fields)
        targets = [(b, 16), (a - d["f"], 0.25), (b - d["f"], 0.25), (b - a, 0.032)]
        bars = []
        for j, (ax, (v, limit)) in enumerate(zip(axes[i], targets, strict=True)):
            if not i:
                ax.set_title(heads[j], loc="left", weight="bold", pad=9)
            bars.append(
                ax.imshow(
                    v,
                    extent=[x[0] - 0.025, x[-1] + 0.025, z[0] - 0.025, z[-1] + 0.025],
                    origin="lower",
                    vmin=-limit if j else 0,
                    vmax=limit,
                    cmap="RdBu_r" if j else RAMP,
                    interpolation="nearest",
                )
            )
            ax.set_xlim(29, 35)
            ax.set_ylim(28.6, 33.4)
            ax.set_xticks([30, 31, 32, 33, 34])
            ax.set_yticks([29, 30, 31, 32, 33])
            if not j:
                ax.set_ylabel(f"Y = {float(d['y']):g} mm\nZ (mm)", weight="bold")
            else:
                ax.set_yticklabels([])
            if i:
                ax.set_xlabel("X (mm)")
            ax.tick_params(length=2, labelsize=9)
    for j, k, title in [
        (0, 0, "von Mises (MPa)"),
        (1, 2, "Difference from FEM (MPa)"),
        (3, 3, "Change of atlas (MPa)"),
    ]:
        x0 = axes[1, j].get_position().x0 + 0.012
        x1 = axes[1, k].get_position().x1 - 0.012
        cbar = fig.colorbar(
            bars[j],
            cax=fig.add_axes([x0, 0.068, x1 - x0, 0.016]),
            orientation="horizontal",
            ticks=np.linspace(*bars[j].get_clim(), 5)
            if j != 1
            else [-0.25, -0.15, -0.05, 0, 0.05, 0.15, 0.25],
        )
        cbar.outline.set_visible(False)
        cbar.ax.tick_params(labelsize=9)
        fig.text((x0 + x1) / 2, 0.011, title, ha="center", size=10, weight="bold")
    fig.savefig(out / "matched-tip.png", dpi=154)
    plt.close(fig)


if __name__ == "__main__":
    fem, out = map(Path, sys.argv[1:])
    data = json.loads((out / "metrics.json").read_text())
    fields = [np.load(out / (n + "16.npz")) for n in ("earlier", "mixed")]
    maps(fem, out, data, fields)
    profiles(fem, out, fields)
    detail(fem, out, fields)
