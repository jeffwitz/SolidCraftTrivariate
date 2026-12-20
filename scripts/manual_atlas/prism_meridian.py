"""Draw the native and transient meridians using their Bézier coefficients."""

import argparse
import json
from pathlib import Path

from local_rim import DARK, LINE, TEAL, boundary, curve, np, plt
from prism_insert import insert


def draw(folder):
    body = json.loads((folder / "base.json").read_bytes())["body"]
    fig = plt.figure(figsize=(12, 7.15), dpi=160, facecolor="white")
    fig.text(
        0.045,
        0.932,
        "One terminal span   /   keeping both joining faces whole",
        fontsize=19,
        weight="bold",
        color=DARK,
    )
    fig.text(
        0.045,
        0.878,
        "Ø8 mm bore   •   radial section   •   2 × 2 mm original span   •   1 mm setbacks or R1 mm",
        fontsize=12,
        color=LINE,
    )
    for i, op in enumerate(("chamfer", "fillet")):
        sectors = insert(body, "feature/bore/wall", 1, 1, rolled=bool(i))
        key = next(
            k
            for k in sectors
            if sectors[k].lower[0, 0, 0, 1] == 0 and sectors[k].lower[0, 0, 0, 0] > 0
        )
        s = sectors[key]
        native = json.loads((folder / (op + ".json")).read_bytes())["body"]
        patches = [
            np.array(p["controls"]).reshape(*p["shape"], 4)[:, 0, :]
            for p in native["parents"]
            if p["id"].startswith(key + "_rim_")
        ]
        assert len(patches) == (5 if i else 2)
        p = max(u + v for u, v in s.wedge)
        line = curve(
            np.stack([s.wedge[p - j, j][0] for j in range(p + 1)]).astype(float)
        )[:, [0, 2]].T
        y = 0.475 - 0.375 * i
        fig.text(0.04, y + 0.17, op.title(), weight="bold", color=DARK, fontsize=14)
        for j, title in enumerate(
            ("Native   /   all hexes", "Trial   /   mixed", "Material triangle")
        ):
            x = 0.16 + 0.282 * j
            ax = fig.add_axes([x, y, 0.228, 0.31])
            ax.set_aspect("equal")
            ax.axis("off")
            if not i:
                fig.text(
                    x + 0.114,
                    0.809,
                    title,
                    weight="bold",
                    ha="center",
                    color=DARK,
                    fontsize=13,
                )
            if j < 2:
                cells = patches if j == 0 else [s.lower[:, 0], s.outer[:, 0]]
                for h in cells:
                    ax.fill(
                        *boundary(h.astype(float))[:, [0, 2]].T,
                        color="#cce6f6",
                        ec=LINE,
                        lw=1.35,
                    )
                ax.plot([4, 4, 6], [6, 8, 8], color=LINE, ls=":", lw=1)
                ax.plot(
                    [4, 6, 6], [6, 6, 8], color=TEAL, lw=3.0, solid_capstyle="round"
                )
                ax.set_xlim(3.9, 6.1)
                ax.set_ylim(5.9, 8.1)
                fig.text(
                    x + 0.114,
                    y - 0.021,
                    (f"{len(cells)} hexes" if j == 0 else "2 hexes + 1 prism"),
                    color=LINE,
                    weight="bold",
                    ha="center",
                    fontsize=11,
                )
            if j:
                ax.fill(
                    np.r_[5, line[0]],
                    np.r_[7, line[1]],
                    color="#ffb96a",
                    ec=LINE,
                    lw=1.4,
                )
                ax.plot(*line, color="#994206", lw=2.2)
            if j == 2:
                ax.plot([4, 4, 5], [7, 8, 8], color=LINE, ls=":", lw=1.2)
                ax.set_xlim(3.7, 5.25)
                ax.set_ylim(6.78, 8.25)
                for a, b, tag, dx, dy in [
                    (4, 7, "A", -0.12, -0.07),
                    (5, 8, "C", 0.045, 0.04),
                    (5, 7, "P", 0.04, -0.085),
                ]:
                    ax.plot(a, b, "o", color=DARK, ms=4)
                    ax.text(a + dx, b + dy, tag, color=DARK, weight="bold", fontsize=11)
                ax.text(4.09, 7.96, "void", va="top", color=LINE, fontsize=10)
                ax.text(
                    4.67,
                    7.26,
                    "solid",
                    ha="center",
                    color=DARK,
                    weight="bold",
                    fontsize=11,
                )
                fig.text(
                    x + 0.114,
                    y - 0.021,
                    "Quarter disk" if i else "Right triangle",
                    color=LINE,
                    weight="bold",
                    ha="center",
                    fontsize=11,
                )
    fig.text(
        0.5,
        0.019,
        "Teal: unchanged joins.     Orange: retained material, not the cutaway.     P: shared apex on the solid side.",
        ha="center",
        color=TEAL,
        fontsize=11,
    )
    fig.savefig(folder / "prism-meridian.png")


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("folder", type=Path)
    draw(arg.parse_args().folder)
