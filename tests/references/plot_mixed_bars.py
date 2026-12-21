"""Visual readout of the nominal patch in mixed-separated-field-protocol."""

from fractions import Fraction as Q
import numpy as np
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from mixed_separated import prepare, solve_components, sample
from mixed_physical import grids, integrate, solve, mech
from test_mixed_separated import bars


def main():
    m = bars(Q(9, 20), Q(11, 20), 1, (0, 0, 0), 0)
    g = grids(m, 4, False)
    job = dict(
        formulation="displacement",
        order=16,
        material=dict(young_mpa=1000.0, poisson=0.0),
        supports=[dict(select=dict(feature="start"), components=[0, 1, 2])],
        loads=[dict(select=dict(feature="end"), vector_mpa=[0, 0, -1])],
        plan=dict(steps=[]),
    )
    q = integrate(m, g)
    q[1][0][g[2]["rows"][0][:, 1] >= 2] = 0
    shared = solve(g, q, job)
    s = prepare(m, g)
    for f, ids in zip(s["F"], s["indices"]):
        for i, j in enumerate(ids):
            if s["origins"][j] == {1}:
                f[i] = 0
    sep, u = solve_components(s, job)
    ny, nz = 81, 180
    t, z = np.meshgrid((np.arange(ny) + 0.5) / ny, (np.arange(nz) + 0.5) / nz)
    params = np.column_stack([np.full(ny * nz, 0.5), t.ravel(), z.ravel()])
    xyz, _, sig = sample(
        s,
        u,
        job["material"],
        np.repeat([0, 1], len(t.ravel())),
        np.tile(params, (2, 1)),
    )
    _, old = mech.evaluator(shared)(xyz, job["material"])
    exact = np.repeat([-1.0, 0.0], ny * nz)
    assert np.max(abs(sig[:, 2, 2] - exact)) < 1e-8
    fields = [a.reshape(2, nz, ny) for a in (old[:, 2, 2], sig[:, 2, 2], exact)]
    lo = np.floor(min(f.min() for f in fields) * 10) / 10
    hi = np.ceil(max(f.max() for f in fields) * 10) / 10
    hi = max(hi, 0.1)
    cmap = LinearSegmentedColormap.from_list(
        "axial",
        [
            (0, "#003b42"),
            ((-0.5 - lo) / (hi - lo), "#61b9a2"),
            (-lo / (hi - lo), "#f8f6ec"),
            (1, "#c44919"),
        ],
        N=2048,
    )
    fg = "#163936"
    fig = plt.figure(figsize=(12, 5.3), facecolor="white")
    fig.text(
        0.04,
        0.915,
        "Two bars separated by a slot",
        fontsize=20,
        weight="bold",
        color=fg,
    )
    fig.text(
        0.04,
        0.848,
        "Mid-plane section    •    1 MPa pressure on the left bar    •    Both bases clamped    •    ν = 0",
        fontsize=11,
        color="#425e5d",
    )
    for j, (field, title) in enumerate(
        zip(
            fields,
            [
                "Shared  ·  540 free DOFs",
                "Separated  ·  720 free DOFs",
                "Analytical solution",
            ],
        )
    ):
        ax = fig.add_axes([0.035 + 0.313 * j, 0.207, 0.29, 0.55])
        ax.set_aspect("equal")
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.024, 1.13)
        for k, a in enumerate((0, 0.55)):
            im = ax.imshow(
                field[k],
                origin="lower",
                extent=(a, a + 0.45, 0, 1),
                cmap=cmap,
                norm=Normalize(lo, hi),
                interpolation="nearest",
            )
            ax.add_patch(
                plt.Rectangle((a, 0), 0.45, 1, facecolor="none", edgecolor=fg, lw=1)
            )
            ax.plot([a, a + 0.45], [0, 0], lw=3, color=fg)
        for y in np.linspace(0.035, 0.415, 6):
            ax.annotate(
                "",
                xy=(y, 1.0),
                xytext=(y, 1.123),
                arrowprops=dict(arrowstyle="-|>", color="#c85122", lw=1.5),
            )
        ax.set_title(title, fontsize=12, weight="bold", color=fg, pad=8)
        ax.axis("off")
    cax = fig.add_axes([0.30, 0.111, 0.52, 0.025])
    fig.text(0.07, 0.11, "Axial stress σzz (MPa)", fontsize=11, color=fg)
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.outline.set_visible(False)
    cb.set_ticks(np.arange(-1.0, hi + 0.001, 0.25))
    cb.ax.tick_params(colors=fg, labelsize=9, length=3)
    fig.text(
        0.5,
        0.015,
        "Uniform 4 × 4 × 4 grid. The white slot is empty. All three fields use the same scale.",
        ha="center",
        color="#476762",
        fontsize=9,
    )
    folder = Path(__file__).resolve().parents[2] / "build/mixed-bars"
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / "split-support.png", dpi=136)
    print("energy", shared["strain_energy_n_mm"], sep["strain_energy_n_mm"])


if __name__ == "__main__":
    main()
