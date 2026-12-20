"""Show FEM spread by group and actual local element diameters, not nominal h."""

import sys
import json
from pathlib import Path
from axial_plot import text, box, plt, LABELS, GROUPS, INK, GRAY, PALE, TEAL, AMBER


def draw(root):
    report = json.loads((root / "scores.json").read_text())["panels"]
    fig = plt.figure(figsize=(14, 6.85), facecolor="white")
    text(fig, 0.034, 0.936, "How much do the two FEM levels disagree?", 21, "bold")
    text(
        fig,
        0.035,
        0.869,
        "Stress tensor spread  (%)      L4 vs L5: prior meshes       N0 vs N1: graded at the blind edge       Green: at most 5%",
        12,
        color=GRAY,
    )
    box(fig, 0.034, 0.818, 0.928, 0.003, INK)
    for i, label in enumerate(LABELS):
        y = 0.615 - 0.055 * i
        text(fig, 0.034, y, label, 11, "bold" if i < 2 else "normal")
        text(
            fig,
            0.178,
            y,
            str(report["old"]["groups"][GROUPS[i]]["count"]),
            10,
            color=GRAY,
            align="right",
        )
    text(fig, 0.034, 0.678, "Region", 12, "bold")
    text(fig, 0.178, 0.678, "n", 11, "bold", GRAY, "right")
    for j, (panel, title) in enumerate(
        [("old", "Original sites"), ("fresh", "New sites")]
    ):
        w = 0.06
        start = 0.204 + j * 0.39
        results = report[panel]
        text(fig, start, 0.754, title, 15, "bold")
        for k, header in enumerate(
            ["P · L", "P · N", "U · L", "U · N", "d₀ mm", "d₁ mm"]
        ):
            x = start + k * w
            text(
                fig,
                x + w / 2,
                0.678,
                header,
                11,
                "bold",
                INK if k < 4 else GRAY,
                "center",
            )
            for i, key in enumerate(GROUPS):
                y = 0.615 - 0.055 * i
                row = results["groups"][key]
                if k < 4:
                    v = row["PU"[k // 2]][("old", "new")[k % 2]]["tensor"]
                    label = f"{100 * v:.2f}"
                    ink, bg = (TEAL, "#d7f0eb") if v <= 0.05 else (AMBER, "#fde9de")
                else:
                    label = "%.2f" % row["diameter"]["N" + str(k - 4)][1]
                    ink, bg = GRAY, PALE
                box(fig, x, y - 0.025, w - 0.002, 0.05, bg)
                text(
                    fig,
                    x + w / 2,
                    y,
                    label,
                    11,
                    "bold" if k in (1, 3) else "normal",
                    ink,
                    "center",
                )
        stats = results["spread"]
        text(
            fig,
            start,
            0.134,
            f"Groups within 5%:    {stats['old']['resolved']}/16   →   {stats['new']['resolved']}/16",
            13,
            "bold",
            TEAL,
        )
    text(
        fig,
        0.035,
        0.052,
        "P: pressure     U: prescribed travel     d₀, d₁: median owner corner diameter for N0, N1.    Agreement is not an error bound.",
        11,
        color=GRAY,
    )
    fig.savefig(root / "spread.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
