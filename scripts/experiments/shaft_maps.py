"""Render physical sections and convergence against the analytical solution."""

from pathlib import Path
import json
import sys
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from shaft_compare import grid, exact, vm, integrals, k, R, L, j1

ink = "#163e39"
green = "#00856c"
orange = "#d46124"
blue = "#3564a7"
plt.rcParams.update(
    {
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.edgecolor": "#9dbaae",
        "figure.facecolor": "#fffdfa",
        "font.size": 11,
    }
)


def save(fig, out):
    fig.savefig(out, dpi=160, bbox_inches="tight")
    plt.close(fig)


def setup(out):
    fig = plt.figure(figsize=(12, 4.6), layout="constrained")
    ax = fig.add_subplot(131, projection="3d")
    a, z = np.meshgrid(np.linspace(0, 2 * np.pi, 100), [0, L])
    ax.plot_surface(
        R * np.cos(a),
        R * np.sin(a),
        z,
        color="#9edec5",
        alpha=0.32,
        linewidth=0,
        shade=False,
    )
    for h in [0, 4, 8, L]:
        ax.plot(R * np.cos(a[0]), R * np.sin(a[0]), h, color=green, lw=1)
    for r in [1.7, 4.5]:
        t = np.arange(8) * np.pi / 4
        ax.quiver(
            r * np.cos(t),
            r * np.sin(t),
            L,
            -np.sin(t),
            np.cos(t),
            0,
            length=1.5 * (r / R + 2 * j1(k * r)),
            color=orange,
            arrow_length_ratio=0.4,
        )
    ax.text(0, 0, -1.7, "Clamped", ha="center")
    ax.set_box_aspect((10, 10, 12))
    ax.set_axis_off()
    ax.set_title("Finite shaft  ·  R = 5 mm, L = 12 mm", weight="bold")
    ax = fig.add_subplot(132)
    r = np.linspace(0, R, 300)
    ax.plot(r, r / R, "--", color=green, label="Classical twist")
    ax.plot(r, r / R + 2 * j1(k * r), color=orange, lw=2.4, label="Applied traction")
    ax.set(
        xlabel="Radius (mm)",
        ylabel="Tangential traction (MPa)",
        title="Equal torque, different loads",
    )
    ax.legend(frameon=False)
    ax.grid(alpha=0.22)
    ax = fig.add_subplot(133)
    d = np.linspace(0, L, 300)
    ax.plot(d, np.cosh(k * (L - d)) / np.cosh(k * L), color=blue, lw=2.4)
    ax.axvspan(0, 2, color=orange, alpha=0.12, label="End region")
    ax.set(
        xlabel="Distance from loaded end (mm)",
        ylabel="Relative mode amplitude",
        title="Decay of the extra shear mode",
    )
    ax.legend(frameon=False)
    ax.grid(alpha=0.22)
    save(fig, out / "shaft-setup.png")


def sections(root, out):
    ref = vm(exact(grid())[1])
    div = LinearSegmentedColormap.from_list("signed", ["#114897", "#faf9ed", "#b52d12"])
    fig, axes = plt.subplots(
        2, 5, figsize=(15, 8.5), layout="constrained", sharex=True, sharey=True
    )
    for i, (name, title) in enumerate(
        [
            ("exact", "Analytical"),
            ("c0-4", "C⁰  ·  n = 4"),
            ("c1-7", "Selective C¹  ·  n = 7"),
            ("thb-8", "THB  ·  4 → 8"),
            ("fem-1.0", "P2 FEM  ·  1 mm"),
        ]
    ):
        if i:
            dofs = json.loads((root / f"{name}-metrics.json").read_text())["free_dofs"]
            title += f"\n{dofs:,} free DOFs"
        v = ref if i == 0 else vm(np.load(root / f"{name}-cut.npz")["s"])
        for j in range(2):
            ax = axes[j, i]
            field = v - ref if j else v
            im = ax.imshow(
                field.reshape(240, 192),
                origin="lower",
                extent=[-4.75, 4.75, 0, 12],
                interpolation="nearest",
                vmin=-0.12 if j else 0,
                vmax=0.12 if j else 2.8,
                cmap=div if j else "viridis",
            )
            if not j:
                ax.set_title(title, weight="bold")
            if i == 0:
                ax.set_ylabel("Height (mm)")
            if j:
                ax.set_xlabel("Signed radius (mm)")
            ax.axhline(10, color=ink if j else "white", lw=0.8, ls="--")
            if i == 4:
                cb = fig.colorbar(
                    im,
                    ax=axes[j, :],
                    orientation="horizontal",
                    shrink=0.72,
                    pad=0.03,
                    extend="both" if j else "max",
                )
                cb.set_label(
                    "Numerical − analytical von Mises (MPa)" if j else "von Mises (MPa)"
                )
    save(fig, out / "shaft-fields.png")


def errors(root, out, report):
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.6), layout="constrained")
    results = {"exact": integrals()}
    for color, label, keys in [
        (green, "C⁰", ["c0-3", "c0-4"]),
        (blue, "Selective C¹", ["c1-5", "c1-7"]),
        (orange, "THB", ["thb-6", "thb-8"]),
        ("#69489d", "P2 FEM", ["fem-1.35", "fem-1.0", "fem-0.7"]),
    ]:
        for name in keys:
            results[name] = json.loads((root / f"{name}-metrics.json").read_text())
        for ax, key, title in zip(
            axes,
            ["cut_u", "cut_sigma", "end_sigma"],
            ["Displacement  ·  cut", "Stress tensor  ·  cut", "Stress tensor  ·  end"],
        ):
            ax.loglog(
                [results[t]["free_dofs"] for t in keys],
                [100 * results[t][key] for t in keys],
                "o-",
                color=color,
                label=label,
                lw=2,
            )
            ax.set(title=title, xlabel="Free displacement DOFs")
    for ax in axes:
        ax.yaxis.set_major_formatter("{x:g}")
        ax.yaxis.set_minor_formatter("{x:g}")
        ax.grid(which="both", alpha=0.2)
        ax.set_xticks([10000, 20000, 40000, 60000], ["10k", "20k", "40k", "60k"])
        ax.tick_params(which="minor", labelbottom=False)
    axes[0].set_ylabel("Relative sample error (%)")
    axes[0].legend(frameon=False)
    save(fig, out / "shaft-errors.png")
    report.write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    root, out, report = map(Path, sys.argv[1:])
    setup(out)
    sections(root, out)
    errors(root, out, report)
