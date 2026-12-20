"""Show actual face jumps separately from differences to the independent FEM."""

import json
from pathlib import Path
import sys
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from readout import vm

INK = "#152c43"
GRAY = "#536879"
PALE = "#edf2f5"
TEAL = "#037873"
AMBER = "#ad4918"
KEYS = ("H0", "Hb", "H1", "A0", "Ab", "A1")
GROUPS = (
    "band-layers",
    "end-layers",
    "band-plug",
    "end-plug",
    "band-adjacent",
    "end-adjacent",
    "band-wall",
    "end-wall",
)
LABELS = (
    "Layers   /   band",
    "Layers   /   ends",
    "Lip in   /   band",
    "Lip in   /   ends",
    "Lip out   /   band",
    "Lip out   /   ends",
    "Wall   /   band",
    "Wall   /   ends",
)


def box(fig, x0, y0, w, h, color):
    fig.add_artist(
        Rectangle(
            (x0, y0),
            w,
            h,
            transform=fig.transFigure,
            facecolor=color,
            edgecolor="none",
            zorder=-1,
        )
    )


def text(fig, x, y, s, size=11, weight="normal", color=INK, align="left"):
    fig.text(x, y, s, fontsize=size, weight=weight, color=color, va="center", ha=align)


def tensor_panel(fig, x, letter, title, d):
    w = 0.055
    text(fig, x, 0.691, letter + "   /   " + title, 15, "bold")
    for i, name in enumerate(("FEM", *KEYS)):
        text(
            fig,
            x + (i + 0.5) * w,
            0.645,
            name,
            11,
            "bold",
            GRAY if i == 0 else INK,
            "center",
        )
    for row, g in enumerate(GROUPS):
        y = 0.601 - row * 0.045
        stats = d["groups"][g]
        if letter == "P":
            text(fig, 0.038, y, LABELS[row], 11, "bold" if row < 2 else "normal")
            text(fig, 0.155, y, str(stats["count"]), 10, "normal", GRAY, "right")
        for i, k in enumerate(("FEM", *KEYS)):
            record = stats["spread"] if i == 0 else stats["variants"][k]
            status = record.get("gate", "ref")
            fill, ink = {
                "pass": ("#ccece6", "#005753"),
                "fail": ("#ffe2d3", "#913110"),
                "unresolved": (PALE, GRAY),
                "ref": ("#d8e6f4", INK),
            }[status]
            box(fig, x + i * w + 0.001, y - 0.020, w - 0.002, 0.040, fill)
            text(
                fig,
                x + (i + 0.5) * w,
                y,
                f"{100 * record['tensor']:.2f}",
                10.8,
                "bold" if status != "unresolved" else "normal",
                ink,
                "center",
            )
    r = d["whole"]
    for i, (tag, label) in enumerate([("axial", "Selected"), ("mantle", "Mantle")]):
        y = 0.167 - i * 0.043
        text(fig, x + 0.5 * w, y, label, 9.5, "bold", INK, "center")
        for j, k in enumerate(KEYS):
            val = r[k]["traction_rms_mpa"][tag]
            s = f"{val:.3f}" if val > 1e-10 else "< 10⁻¹⁰"
            text(
                fig,
                x + (j + 1.5) * w,
                y,
                s,
                10,
                "bold" if k[-1] == "1" else "normal",
                TEAL if val < 1e-10 else INK,
                "center",
            )


def comparison(folder, report):
    fig = plt.figure(figsize=(14.4, 9.3), facecolor="white")
    text(
        fig,
        0.038,
        0.949,
        "Blind floor   /   Continuity versus stress accuracy",
        24,
        "bold",
    )
    text(
        fig,
        0.038,
        0.895,
        "H   All hexes      A   16 prisms at the turns           0   Original C⁰      b   Matched C⁰ correction      1   Axial C¹ with that correction",
        12,
        "normal",
        GRAY,
    )
    box(fig, 0.038, 0.852, 0.922, 0.003, INK)
    text(fig, 0.038, 0.812, "Stress tensor difference to L5 FEM   (%)", 15, "bold")
    text(
        fig,
        0.038,
        0.767,
        "FEM column: L4–L5 spread.   Grey: spread > 5%, unresolved.   Green: both local checks pass.   Orange: at least one fails.",
        11.5,
        "normal",
        GRAY,
    )
    text(fig, 0.038, 0.645, "Region", 11, "bold")
    text(fig, 0.155, 0.645, "n", 11, "bold", GRAY, "right")
    for x, k, t in [(0.171, "P", "Pressure"), (0.584, "U", "Prescribed displacement")]:
        tensor_panel(fig, x, k, t, report[k])
    box(fig, 0.038, 0.238, 0.928, 0.002, INK)
    text(
        fig, 0.038, 0.203, "Traction jump   /   Area-weighted RMS  (MPa)", 12.5, "bold"
    )
    text(
        fig,
        0.038,
        0.061,
        "At 1, only the three layer joins in the plug are made C¹.  The mantle connects the plug to the surrounding solid and stays C⁰.",
        11,
        "normal",
        GRAY,
    )
    fig.savefig(folder / "comparison.png", dpi=150)
    plt.close(fig)


def profiles(folder):
    # Place nearby stations on the same row for both loads. Each mark is one
    # value; no field interpolation, averaging or projection onto another mesh.
    sites = np.load(folder / "sites.npz")
    mask = np.char.endswith(sites["group"], "-layers")
    positions = sites["positions"][mask]
    depth = np.unique(positions[:, 3])
    xyz = sites["xyz"][mask]
    end = np.char.startswith(sites["group"][mask], "end-")
    fig, axes = plt.subplots(2, 6, figsize=(15, 7.8), sharey="row", sharex=True)
    fig.subplots_adjust(
        left=0.065, bottom=0.15, right=0.98, top=0.76, hspace=0.22, wspace=0.10
    )
    text(fig, 0.045, 0.944, "Inside the plug   /   Raw von Mises stress", 22, "bold")
    text(
        fig,
        0.045,
        0.883,
        "Each column is a plane at a fixed depth behind the blind floor.   136 sites per plane, 0.63 mm inward from the footprint.",
        12,
        "normal",
        GRAY,
    )
    for i, (load, title) in enumerate([("P", "Pressure"), ("U", "Prescribed travel")]):
        with np.load(folder / "fem.npz") as s:
            curves = {f"FEM L{k}": vm(s[load + str(k)][mask]) for k in (4, 5)}
        for key in ("H0", "H1", "A0", "A1"):
            with np.load(folder / f"{key}{load}6-stress.npz") as s:
                curves[key] = vm(s["near"][mask])
        styles = [
            ("x", GRAY, 15, 0.8),
            ("o", INK, 26, 1),
            ("s", "#1f86be", 14, 0.9),
            ("^", "#03598c", 15, 0.9),
            ("s", "#eb9432", 12, 0.9),
            ("^", "#ab4218", 10, 0.9),
        ]
        for j, d in enumerate(depth):
            ax = axes[i, j]
            keep = positions[:, 3] == d
            if keep.sum() != 136 or end[keep].sum() != 32:
                raise ValueError("incomplete depth")
            if i == 0:
                ax.set_title(
                    f"+{d:.2f} mm", fontsize=12, weight="bold", color=INK, pad=9
                )
            for (name, values), (marker, color, size, alpha) in zip(
                curves.items(), styles, strict=True
            ):
                opts = (
                    {"facecolors": "none", "edgecolors": color}
                    if marker == "o"
                    else {"color": color}
                )
                ax.scatter(
                    xyz[keep, 0],
                    values[keep],
                    marker=marker,
                    s=size,
                    alpha=alpha,
                    label=name,
                    linewidths=0.8,
                    **opts,
                )
            ax.set_axisbelow(True)
            ax.grid(color=PALE)
            ax.tick_params(colors=GRAY, labelsize=9, length=0)
            ax.spines[:].set_visible(False)
            if not j:
                ax.set_ylabel(title + "\nMPa", fontsize=11, weight="bold", color=INK)
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        loc="upper right",
        bbox_to_anchor=(0.98, 0.97),
        ncol=6,
        frameon=False,
        columnspacing=0.85,
        handletextpad=0.1,
        markerscale=1.6,
        fontsize=11,
    )
    text(
        fig,
        0.52,
        0.06,
        "Physical X coordinate (mm)  •  Two sides of the footprint share the same projection.  Overlaid marks may coincide.",
        11,
        "normal",
        GRAY,
        "center",
    )
    fig.savefig(folder / "profiles.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    comparison(out, json.loads((out / "scores.json").read_text()))
    profiles(out)
