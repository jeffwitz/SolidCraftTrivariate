"""Read the archived comparisons and plot the actual fitted curves."""

import json
from pathlib import Path
import sys
import matplotlib.pyplot as plt
import numpy as np
import inglis
from native_turn import construct
from ring import chart

DARK = "#183454"
ORANGE = "#c24919"
GREEN = "#00796b"


def comparison():
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), layout="constrained")
    ax = axes[0]
    aspects = [1, 2, 4, 6, 8]
    data = [json.loads(Path(f"matched-{a}.json").read_text()) for a in aspects]
    assert all(r["gates"]["equal_count"] for r in data)
    for name, color, label, d in [
        ("major", ORANGE, "Gap at tips", -0.19),
        ("minor", GREEN, "Through tips", 0.19),
    ]:
        y = [100 * r[name]["9"]["profile"] for r in data]
        bars = ax.bar(np.arange(len(y)) + d, y, 0.37, label=label, color=color)
        ax.bar_label(bars, fmt="%.2f", padding=3, fontsize=9)
    ax.axhline(5, color=DARK, ls=":", label="5% gate")
    ax.set(
        xticks=range(5),
        xticklabels=aspects,
        ylim=(0, 19),
        xlabel="Ellipse aspect ratio a/b",
        ylabel="Relative wall tensor error (%)",
        title="Same 1,912 free DOFs · level 2",
    )
    ax.legend(frameon=False)
    ax = axes[1]
    curves = np.load("aspect-8.npz")
    u = np.arange(4096) / 4096
    z, t, _ = chart(8, u, 0)
    s = inglis.solution(z, 8, 70000, 0.33)[1]
    ref = np.sum(s[:, :2], axis=1)  # traction-free, so the trace equals hoop stress
    angle = np.angle(z.real / 8 + 1j * z.imag, deg=True)
    ix = np.argsort(angle)
    for v, color, label, style in [
        (curves["blocked4"], ORANGE, "Gap · 1,912", "-"),
        (curves["open4"], GREEN, "Through · 2,848", "-"),
        (ref, DARK, "Inglis", "--"),
    ]:
        ax.plot(angle[ix], v[ix], color=color, lw=2, ls=style, label=label)
    ax.set(
        xlim=(-13, 13),
        xlabel="Ellipse parameter angle (degrees)",
        ylabel="Hoop stress / far-field tension",
        title="Aspect 8 · final spaces (unequal DOFs)",
    )
    ax.legend(frameon=False)
    for axis in axes:
        axis.spines[["top", "right"]].set_visible(False)
    fig.savefig("comparison.png", dpi=155)


def collars(source):
    fig, axes = plt.subplots(1, 2, figsize=(10, 5), layout="constrained")
    rows = json.loads(Path("extended.json").read_text())["peaks"]
    for j, (ax, patch) in enumerate(zip(axes, construct(source, True))):
        path, turn, d, *_ = patch
        for x, z in path:
            X, Z = [
                np.polynomial.Polynomial(
                    [float(p.get((k, 0, 0), 0)) for k in range(4)]
                )(np.linspace(0, 1, 100))
                for p in (x, z)
            ]
            ax.fill_betweenx(Z, X, X + float(d), color="#d5ede9", linewidth=0)
            ax.plot(X, Z, color=DARK, lw=2)
            ax.plot(X + float(d), Z, color=GREEN, lw=1)
            for k in (0, -1):
                ax.plot([X[k], X[k] + float(d)], [Z[k], Z[k]], color=GREEN, lw=0.55)
        for p in rows:
            x, _, z = p["xyz"]
            if (x > 0) != bool(j):
                continue
            color = GREEN if p["local"][j] else ORANGE
            ax.scatter(x, z, color=color, edgecolors="white", s=62, zorder=5)
            ax.annotate(
                f"{p['line']} · {p['offset']} mm",
                (x, z),
                xytext=((8 if j else -8), 5),
                textcoords="offset points",
                ha="left" if j else "right",
                color=color,
                weight="bold",
            )
        ax.set_aspect("equal")
        ax.set(
            xlabel="X (mm)",
            ylabel="Z (mm)",
            xlim=((-12.4, -5.7) if not j else (27.8, 34.5)),
            ylim=((29, 35.6) if not j else (27.4, 34)),
            title=["Left turn · section B", "Right turn · section A"][j],
        )
    fig.suptitle(
        "Native opening · translated layers (detail) and previous FEM peaks",
        color=DARK,
        weight="bold",
    )
    fig.savefig("collars.png", dpi=155)


if __name__ == "__main__":
    comparison()
    collars(Path(sys.argv[1]))
