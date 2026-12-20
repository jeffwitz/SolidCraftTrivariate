"""Figures 6 and 8: a univariate illustration, then the actual C5 records."""

import numpy as np
from matplotlib.lines import Line2D
from style import (
    INK,
    SLATE,
    SEA,
    BLUE,
    LILAC,
    GOLD,
    PALE,
    RESULTS,
    sheet,
    panel,
    save,
    data,
)
from space import line
from turn_plot import lobes


def dimension(fig, old, turn):
    ax = fig.add_axes([0.594, 0.225, 0.38, 0.59])
    uniform = old["hierarchy"]["uniform_free"] + [turn["hierarchy"]["uniform_free"]]
    local = [old["fitted"][k]["free"] for k in ["L0q6", "L1q4", "L2q6"]] + [
        turn["fitted"]["Tq6"]["free"]
    ]
    ax.set_yscale("log")
    ax.set_yticks([1e5, 1e6, 1e7], ["100k", "1M", "10M"])
    ax.set_xticks(range(4), ["L0", "L1", "L2", "L3"])
    ax.plot(uniform, ls="--", marker="s", ms=4, color=LILAC)
    ax.plot(local, marker="o", ms=4, color=SEA)
    ax.set(xlim=(-0.13, 3.35), ylim=(9e4, 4e7))
    ax.grid(axis="y")
    ax.text(
        3, uniform[-1] * 1.33, "Uniform   14,599,923", color=LILAC, ha="right", size=8.1
    )
    ax.text(3, local[-1] * 0.45, "Local   375,660", color=SEA, ha="right", size=8.1)


def truncation(fig):
    # Nested spaces on [0,1] with 4 and 8 spans, refinement domain [1/2,1].
    # Use insertion rather than sampling for the coefficients of the truncation.
    ax = fig.add_axes([0.053, 0.225, 0.40, 0.59])
    coarse, fine = line(4), line(8)
    inserted = coarse
    for k in np.arange(1, 8, 2) / 8:
        inserted = inserted.insert_knot(k)
    active = fine.t[:-3] >= 0.5
    c = inserted.c.copy()
    c[active] = 0
    t = np.linspace(0, 1, 401)
    phi = fine(t)
    assert np.allclose(phi @ inserted.c, coarse(t))
    assert np.allclose((phi @ c).sum(axis=1) + phi[:, active].sum(axis=1), 1)
    ax.axvspan(0.5, 1, color=PALE)
    ax.axvline(0.5, ls=":", lw=1, c=SLATE)
    ax.plot(t, phi[:, active], lw=1.1, color=BLUE, alpha=0.72)
    ax.plot(t, coarse(t)[:, 3], ls="--", color=GOLD, lw=1.7)
    ax.plot(t, phi @ c[:, 3], color=SEA, lw=2.15)
    ax.set(xlim=(0, 1), ylim=(0, 1.08), yticks=[0, 0.5, 1], xticks=np.arange(5) / 4)
    ax.set_xticklabels(["0", "¼", "½", "¾", "1"])
    fig.legend(
        [
            Line2D([], [], c=col, lw=1.7, ls=ls)
            for col, ls in [(GOLD, "--"), (SEA, "-"), (BLUE, "-")]
        ],
        ["Coarse function", "Truncated remainder", "New fine functions"],
        ncol=3,
        loc="center",
        bbox_to_anchor=(0.5, 0.052),
    )


def local(old, turn):
    fig = sheet(2.84)
    panel(fig, 0.012, 0.932, "A", "Truncation on a half-interval")
    panel(fig, 0.531, 0.932, "B", "Free displacement components")
    truncation(fig)
    dimension(fig, old, turn)
    save(fig, "06-thb")


def comparison(turn):
    fig = sheet(4.10)
    panel(fig, 0.01, 0.943, "A", "Relative profile difference")
    panel(fig, 0.501, 0.943, "B", "D at 0.75 mm: competing maxima")
    ax = fig.add_axes([0.116, 0.178, 0.33, 0.693])
    scope = turn["reference"] | turn["fitted"]
    markers = [
        ("P4", "FEM P4", SLATE, "|", ":"),
        ("q8", "Native", LILAC, "s", "--"),
        ("host", "B-rep", BLUE, "^", "-."),
        ("L2q6", "L2", GOLD, "D", ":"),
        ("Tq6", "L3", SEA, "o", "-"),
    ]
    ax.axhspan(3.5, 7.5, color=PALE)
    for i, (tag, _, col, sym, _) in enumerate(markers):
        y = 100 * np.array([scope[tag]["vm"], turn["reserved"][tag]["vm"]]).ravel()
        ax.scatter(y, np.arange(8) + (i - 2) * 0.154, color=col, s=15, marker=sym)
    ax.set_yticks(
        range(8),
        [
            k + "  /  " + off
            for k in "ABCD"
            for off in ["0.50", "1.00" if k in "AB" else "0.75"]
        ],
    )
    ax.set(xlim=(0, 1.62), ylim=(7.5, -0.5), xlabel="Difference to FEM P5 (%)")
    ax.grid(axis="x")
    x, y, peaks = lobes(RESULTS / "recipe-turn-thb")
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(x, axis=0), axis=1))]
    length = s[-1] + np.linalg.norm(x[0] - x[-1])
    markers.append(("P5", "FEM P5", INK, "o", "-"))
    for i in [0, 1]:
        ax = fig.add_axes([0.587, 0.564 - i * 0.386, 0.39, 0.306])
        ds = (s - s[peaks["P5"]["stations"][i]] + length / 2) % length - length / 2
        indices = ds.argsort()
        indices = indices[abs(ds[indices]) < 1.6]
        for k, _, color, _, ls in markers:
            j = peaks[k]["stations"][i]
            ax.plot(
                ds[indices],
                y[k][indices],
                lw=1.55 if k in ("P5", "Tq6") else 1,
                ls=ls,
                c=color,
            )
            if k in ("P5", "Tq6", "L2q6"):
                ax.plot(ds[j], y[k][j], "o", c=color, ms=3.5)
        ax.set(
            xlim=(-1.5, 1.5),
            ylim=(4.8, 5.55),
            ylabel="VM (MPa)",
            yticks=[4.8, 5, 5.2, 5.4],
        )
        ax.grid(axis="y")
        ax.text(
            0.02,
            0.84,
            ("Left", "Right")[i],
            transform=ax.transAxes,
            color=SLATE,
            weight="bold",
            size=8,
        )
        if i:
            ax.set_xlabel("Distance from local P5 peak (mm)")
        else:
            ax.tick_params(labelbottom=False)
    fig.legend(
        [
            Line2D([], [], color=col, ms=4, marker=sym, lw=1.3, ls=ls)
            for k, label, col, sym, ls in markers
        ],
        [v[1] for v in markers],
        bbox_to_anchor=(0.51, 0.036),
        ncol=6,
        loc="center",
        columnspacing=1.25,
        handletextpad=0.5,
        handlelength=1.8,
    )
    save(fig, "08-comparison")


if __name__ == "__main__":
    fields = data("recipe-field/metrics.json")
    graded = data("recipe-turn-thb/metrics.json")
    assert (
        fields["mesh"]
        == graded["mesh"]
        == data("recipe-cross-web/report.json")["after"]["sha256"]
    )
    local(fields, graded)
    comparison(graded)
