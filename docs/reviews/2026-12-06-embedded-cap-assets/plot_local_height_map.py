#!/usr/bin/env python3
"""Analytic illustration of two cap-height parameter maps, not corpus output.

Run with Python, NumPy and Matplotlib. The PNG is written beside this script.
The two panels have exactly the same physical material domain. Only the
parameter maps differ; the neighbor is reparameterized in the first panel
and retains its original linear height map in the second.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon
import numpy as np


L, H, R = 3.0, 5.0, 1.0
Z0 = H - R
T = np.linspace(0.0, 1.0, 401)
U = np.linspace(0.0, 1.0, 301)
BLUE = "#0067a8"
GRID = "#9aa7ad"
EDGE = "#263842"
LEFT_FILL = "#edf4f7"
OLD_RIGHT = "#fff0d9"
NEW_RIGHT = "#e9f4ed"


def profile(t):
    q = 1.0 + t * t
    return 2.0 * R * t * t / q, Z0 + 2.0 * R * t / q


def left_map(u, t, localized):
    delta, z_fillet = profile(t)
    x = L * u + (1.0 - u) * delta
    z_linear = Z0 + R * t
    z = z_linear + (1.0 - u) * (z_fillet - z_linear) if localized else z_fillet
    return x, np.broadcast_to(z, np.broadcast(x, z).shape)


def right_height(t, localized):
    return Z0 + R * t if localized else profile(t)[1]


def panel(ax, localized):
    delta, z_arc = profile(T)
    boundary = np.column_stack((delta, z_arc))
    boundary = np.vstack((boundary, [L, H], [L, Z0]))
    ax.add_patch(Polygon(boundary, facecolor=LEFT_FILL, edgecolor="none"))
    ax.add_patch(Polygon(
        [[L, Z0], [2 * L, Z0], [2 * L, H], [L, H]],
        facecolor=NEW_RIGHT if localized else OLD_RIGHT,
        edgecolor="none",
    ))

    # Two additional parameter lines make the internal map visible without
    # crowding the drawing. Their positions have no geometric significance.
    for u in (1.0 / 3.0, 2.0 / 3.0):
        x, z = left_map(u, T, localized)
        ax.plot(x, z, color=GRID, lw=0.8, alpha=0.65)
        ax.plot([L + L * u] * 2, [Z0, H], color=GRID, lw=0.8, alpha=0.65)

    for t in (0.25, 0.5, 0.75):
        highlight = t == 0.5
        color, width = (BLUE, 2.35) if highlight else (GRID, 1.0)
        x, z = left_map(U, t, localized)
        ax.plot(x, z, color=color, lw=width, zorder=4)
        zr = right_height(t, localized)
        ax.plot([L, 2 * L], [zr, zr], color=color, lw=width, zorder=4)

    # Identical physical boundary in both panels.
    ax.plot(delta, z_arc, color=EDGE, lw=1.8, zorder=5)
    ax.plot([R, 2 * L, 2 * L, 0], [H, H, Z0, Z0], color=EDGE, lw=1.8, zorder=5)
    ax.plot([L, L], [Z0, H], color=EDGE, lw=1.35, linestyle=(0, (4, 3)), zorder=6)

    zh = right_height(0.5, localized)
    ax.plot([L], [zh], marker="o", ms=5.5, color=BLUE, zorder=7)
    ax.annotate(
        "z = " + f"{zh:.2f}".replace(".", ",") + " mm",
        xy=(L, zh), xytext=(10, 7), textcoords="offset points",
        color=BLUE, fontsize=11, weight="semibold",
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.2, "alpha": 0.94},
        zorder=8,
    )
    ax.annotate(
        "t = 1/2", xy=(5.28, zh), xytext=(0, -17), textcoords="offset points",
        color=BLUE, fontsize=12, ha="center", weight="semibold",
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.0, "alpha": 0.90},
        zorder=8,
    )

    ax.text(1.7, 5.075, "Parent édité", ha="center", va="bottom", color=EDGE, fontsize=12)
    ax.text(
        4.5, 5.075, "Voisin conservé" if localized else "Voisin reparamétré",
        ha="center", va="bottom", color=EDGE, fontsize=12,
    )
    ax.text(3.0, 3.915, "Interface", ha="center", va="top", color=EDGE, fontsize=11)
    ax.set_title(
        "B · Hauteur localisée" if localized else "A · Hauteur globale",
        loc="left", pad=25, color=EDGE, fontsize=15, weight="bold",
    )
    ax.set_xlim(-0.15, 6.15)
    ax.set_ylim(3.78, 5.20)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([0, 1, 3, 6])
    ax.set_yticks([4.0, 4.5, 5.0], labels=["4", "4,5", "5"])
    ax.tick_params(labelsize=11, colors=EDGE, length=3)
    ax.spines[["right", "top"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#aebac0")
    ax.set_ylabel("Hauteur z (mm)", color=EDGE, fontsize=12, labelpad=10)


plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})
fig, axes = plt.subplots(2, 1, figsize=(12.8, 8.2))
fig.subplots_adjust(left=0.085, right=0.975, top=0.840, bottom=0.180, hspace=0.53)
for ax, localized in zip(axes, (False, True)):
    panel(ax, localized)
axes[1].set_xlabel("Position dans la section (mm)", color=EDGE, fontsize=12, labelpad=7)
fig.suptitle("Même congé, deux paramétrages", x=0.085, y=0.976,
             ha="left", fontsize=21, color=EDGE, weight="bold")
fig.text(0.085, 0.920, "Même géométrie · Bande supérieure de 1 mm · Rayon de 1 mm",
         fontsize=12, color="#526774")
fig.legend(
    handles=[
        Line2D([0], [0], color=BLUE, lw=2.35, label="Même paramètre t = 1/2"),
        Line2D([0], [0], color=GRID, lw=1.0, label="Autres lignes de paramètres"),
    ],
    loc="lower center", bbox_to_anchor=(0.53, 0.052), ncol=2,
    frameon=False, fontsize=11, handlelength=2.3, columnspacing=3.0,
)
fig.text(0.085, 0.021,
         "Illustration analytique — L = 3 mm, H = 5 mm, r = 1 mm — Hors corpus",
         fontsize=10, color="#647680")

destination = Path(__file__).with_name("global_vs_local_height_map.png")
fig.savefig(destination, dpi=180)
print(destination)
