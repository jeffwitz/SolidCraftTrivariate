#!/usr/bin/env python3
"""Generate the kernel reference figures (docs/figures/kernel/*.svg).

Inputs: the native bodies dumped by `scripts/figures/kernel_data` into
`docs/figures/kernel/data/` (see `docs/architecture/kernel-history.md`,
section 13), plus closed-form formulas for the cap height figure.

Evaluation here is floating point and only draws pictures; the numbers
printed on the figures are numerical observations, not certificates.

Usage: python3 scripts/figures/kernel_figures.py [--data DIR] [--out DIR]
Requires numpy and matplotlib.
"""
import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
plt.rcParams.update(
    {
        "svg.fonttype": "none",
        "svg.hashsalt": "kernel-figures",
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)

INK = "#1f2933"
MUTED = "#7b8794"
CHANGED = "#f0a35e"
UNCHANGED = "#d9dee4"
WALL = "#1f2933"
CUT = "#3b82c4"
PROTECTED = "#c62828"
FILLET = "#6a4c93"
PALETTE = ["#cfe3f5", "#f6d6ad", "#d5ecd4", "#ead7ef", "#fbe3e3", "#e2e8c8", "#d4ecec", "#efe3cf"]


# --------------------------------------------------------------------------
# NURBS evaluation (floating point, drawing only)
# --------------------------------------------------------------------------


def ratio(r):
    return r[0] / r[1]


class Parent:
    """A `native_nurbs_body_v1` parent: degrees, knots, shape, controls."""

    def __init__(self, data):
        self.id = data["id"]
        self.degrees = data["degrees"]
        self.knots = [np.array([ratio(k) for k in axis]) for axis in data["knots"]]
        self.knots_exact = [[Fraction(k[0], k[1]) for k in axis] for axis in data["knots"]]
        self.shape = data["shape"]
        su, sv, sw = self.shape
        c = np.array(data["controls"], dtype=float)
        self.controls = c.reshape(su, sv, sw, 4)
        self.raw = data

    def breaks(self, axis):
        return sorted(set(self.knots_exact[axis]))

    def basis(self, axis, t):
        """B-spline basis values of one axis at t (Cox-de Boor)."""
        p, U, n = self.degrees[axis], self.knots[axis], self.shape[axis]
        t = min(max(t, U[0]), U[-1])
        if t >= U[-1]:
            span = n - 1
        else:
            span = max(i for i in range(p, n) if U[i] <= t)
        N = np.zeros(p + 1)
        N[0] = 1.0
        left, right = np.zeros(p + 1), np.zeros(p + 1)
        for j in range(1, p + 1):
            left[j] = t - U[span + 1 - j]
            right[j] = U[span + j] - t
            saved = 0.0
            for r in range(j):
                den = right[r + 1] + left[j - r]
                tmp = N[r] / den if den != 0 else 0.0
                N[r] = saved + right[r + 1] * tmp
                saved = left[j - r] * tmp
            N[j] = saved
        full = np.zeros(n)
        full[span - p : span + 1] = N
        return full

    def point(self, u, v, w):
        bu, bv, bw = self.basis(0, u), self.basis(1, v), self.basis(2, w)
        h = np.einsum("i,j,k,ijkm->m", bu, bv, bw, self.controls)
        return h[:3] / h[3]


def parents(body):
    return [Parent(p) for p in body["parents"]]


def side_polyline(parent, axis, upper, w=0.0, samples=48):
    """Bottom-face boundary side of a parent (`axis` 0 or 1 fixed)."""
    fixed = 1.0 if upper else 0.0
    ts = np.linspace(0.0, 1.0, samples)
    if axis == 0:
        return np.array([parent.point(fixed, t, w) for t in ts])
    return np.array([parent.point(t, fixed, w) for t in ts])


def outline(parent, w=0.0, samples=48):
    """Closed boundary of the bottom face in the order v=0, u=1, v=1, u=0."""
    s = [
        side_polyline(parent, 1, False, w, samples),
        side_polyline(parent, 0, True, w, samples),
        side_polyline(parent, 1, True, w, samples)[::-1],
        side_polyline(parent, 0, False, w, samples)[::-1],
    ]
    return np.vstack(s)


def interface_sides(body):
    sides = set()
    for i in body["interfaces"]:
        for r in (i["first"], i["second"]):
            if r["axis"] != 2:
                sides.add((r["parent"], r["axis"], r["upper"]))
    return sides


def save(fig, out, name):
    path = out / name
    fig.savefig(path, format="svg", metadata={"Date": None}, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {path.relative_to(ROOT)}")


def plan_view(ax, body, fills, label=True):
    """Top view of a body: parents, knot lines, walls, cut interfaces."""
    cuts = interface_sides(body)
    for k, p in enumerate(parents(body)):
        poly = outline(p)
        ax.fill(poly[:, 0], poly[:, 1], color=fills(k, p), zorder=1, linewidth=0)
        # Interior knot lines (C0 breaks) along u and v, at w = 0.
        for axis in (0, 1):
            for b in p.breaks(axis)[1:-1]:
                t = float(b)
                ts = np.linspace(0, 1, 40)
                pts = np.array([p.point(t, s, 0.0) if axis == 0 else p.point(s, t, 0.0) for s in ts])
                ax.plot(pts[:, 0], pts[:, 1], color=MUTED, lw=0.6, ls=(0, (2, 2)), zorder=2)
        for axis in (0, 1):
            for upper in (False, True):
                pts = side_polyline(p, axis, upper)
                is_cut = (p.id, axis, upper) in cuts
                ax.plot(
                    pts[:, 0],
                    pts[:, 1],
                    color=CUT if is_cut else WALL,
                    lw=1.0 if is_cut else 1.8,
                    zorder=3,
                )
        corners = np.array([p.point(a, b, 0.0) for a in (0.0, 1.0) for b in (0.0, 1.0)])
        ax.plot(corners[:, 0], corners[:, 1], "o", color=INK, ms=2.5, zorder=4)
        if label:
            c = p.point(0.5, 0.5, 0.0)
            ax.text(c[0], c[1], p.id.replace("_layer0", "").replace("patch", "P"), ha="center", va="center", fontsize=7, color=INK, zorder=5)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")


# --------------------------------------------------------------------------
# Figure 1: ring planner around two holes
# --------------------------------------------------------------------------


def figure_ring(data, out):
    d = json.loads((data / "ring_two_holes.json").read_text())
    body, s = d["body"], d["structure"]
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    plan_view(ax, body, lambda k, p: PALETTE[k % len(PALETTE)])
    ax.set_title(
        "Ring planner body around two holes (plan view, z = 0)\n"
        f"{s['parents']} parents, {s['spans']} spans, {s['controls']} controls; one parent per patch and layer"
    )
    from matplotlib.lines import Line2D

    handles = [
        Line2D([], [], color=WALL, lw=1.8, label="design wall (outline, hole)"),
        Line2D([], [], color=CUT, lw=1.0, label="cut = interface between parents"),
        Line2D([], [], color=MUTED, lw=0.6, ls=(0, (2, 2)), label="interior knot (C0 break, not a host edge)"),
        Line2D([], [], color=INK, marker="o", ls="", ms=2.5, label="patch corner"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, frameon=False, fontsize=8)
    ax.text(
        0.0,
        -0.42,
        "Data: section_patches::native_body on a 40 x 20 x 8 mm corpus plate with a circular and a square hole\n"
        "(docs/figures/kernel/data/ring_two_holes.json, main d470934). Holes are separated by an axis line; "
        "each face with a hole gets a ring of four cuts.",
        transform=ax.transAxes,
        fontsize=7,
        color=MUTED,
        va="top",
    )
    save(fig, out, "ring-planner-two-holes.svg")


# --------------------------------------------------------------------------
# Figure 2: one parent, its spans, cells and design regions
# --------------------------------------------------------------------------


def figure_parent(data, out):
    d = json.loads((data / "native_cap_edit.json").read_text())
    body = d["after"]
    target = "patch2_layer0"
    p = next(Parent(x) for x in body["parents"] if x["id"] == target)
    regions = [r for r in body["boundary_regions"] if r["region"]["parent"] == target]
    wall = [r for r in regions if r["region"]["axis"] == 1 and r["region"]["upper"]]
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.6), gridspec_kw={"width_ratios": [1.1, 1, 1.1]})

    # (a) parameter cube with knot planes.
    ax = axes[0]
    ax.set_title("(a) Parameter domain of one parent")
    proj = lambda u, v, w: (u + 0.45 * v, w + 0.3 * v)  # noqa: E731
    edges = [((0, 0, 0), (1, 0, 0)), ((0, 0, 0), (0, 1, 0)), ((0, 0, 0), (0, 0, 1)), ((1, 0, 0), (1, 1, 0)),
             ((1, 0, 0), (1, 0, 1)), ((0, 1, 0), (1, 1, 0)), ((0, 1, 0), (0, 1, 1)), ((0, 0, 1), (1, 0, 1)),
             ((0, 0, 1), (0, 1, 1)), ((1, 1, 0), (1, 1, 1)), ((1, 0, 1), (1, 1, 1)), ((0, 1, 1), (1, 1, 1))]
    for a, b in edges:
        (x0, y0), (x1, y1) = proj(*a), proj(*b)
        ax.plot([x0, x1], [y0, y1], color=INK, lw=1.0)
    for w in p.breaks(2)[1:-1]:
        w = float(w)
        pts = [proj(0, 0, w), proj(1, 0, w), proj(1, 1, w), proj(0, 1, w), proj(0, 0, w)]
        ax.plot(*zip(*pts), color=FILLET, lw=1.0, ls=(0, (3, 2)))
        x, y = proj(1, 1, w)
        ax.text(x + 0.03, y, f"w knot {Fraction(w).limit_denominator(64)}", fontsize=7, color=FILLET, va="center")
    ax.text(*proj(0.5, 0, -0.08), "u", ha="center", va="top")
    ax.text(*proj(1.04, 0.5, 0), "v", ha="left")
    ax.text(*proj(-0.06, 0, 0.5), "w", ha="right")
    ax.text(*proj(0.5, 0, 0.45), "span 1:\nlinear extrusion", ha="center", fontsize=7)
    ax.text(*proj(0.5, 0, 0.93), "span 2: treatment", ha="center", fontsize=7, va="center")
    ax.set_xlim(-0.2, 1.75)
    ax.set_ylim(-0.2, 1.45)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.text(0.0, -0.08, f"{p.id}: degrees {p.degrees},\ncontrol shape {p.shape}.\n"
            "Spans = knot cells; each span is\nextracted as a Bezier cell (a temporary\n"
            "view for certificates and export).", transform=ax.transAxes, fontsize=7, color=MUTED, va="top")

    # (b) design regions on the treated side (v = 1): (u, w) rectangle.
    ax = axes[1]
    ax.set_title("(b) Design regions of the side v = 1")
    colors = {"through_wall": UNCHANGED, "cap_fillet": "#d7c4ec"}
    for r in wall:
        (u0, u1), (w0, w1) = [[ratio(a), ratio(b)] for a, b in r["region"]["domain"]]
        role = r["lineage"]["role"]
        ax.add_patch(plt.Rectangle((u0, w0), u1 - u0, w1 - w0, facecolor=colors.get(role, "white"), edgecolor=INK, lw=1.0))
        ax.text((u0 + u1) / 2, (w0 + w1) / 2, role, ha="center", va="center", fontsize=8)
        rails = r["metadata"].get("contact_rails") if isinstance(r["metadata"], dict) else None
        if rails:
            ax.plot([u0, u1], [w0, w0], color=PROTECTED, lw=2.0)
            ax.plot([u0, u1], [w1, w1], color=PROTECTED, lw=2.0)
            ax.text(0.5, w0 - 0.04, "contact rail with the wall", ha="center", va="top", fontsize=7, color=PROTECTED)
            ax.text(0.5, w1 + 0.02, "contact rail with the cap", ha="center", va="bottom", fontsize=7, color=PROTECTED)
    ax.set_xlim(-0.05, 1.05)
    ax.set_ylim(-0.05, 1.12)
    ax.set_xlabel("u (parameter)")
    ax.set_ylabel("w (parameter)")
    ax.text(0, -0.25, "One host face per region and parent (S1):\nthe knot w = 7/8 is a region boundary here only\nbecause the regions change there.",
            transform=ax.transAxes, fontsize=7, color=MUTED, va="top")

    # (c) physical vertical section through the parent at u = 1/2.
    ax = axes[2]
    ax.set_title("(c) Physical section at u = 1/2")
    base = p.point(0.5, 0.0, 0.0)
    far = p.point(0.5, 1.0, 0.0)
    e = (far - base)[:2]
    e = e / np.linalg.norm(e)
    coord = lambda x: (np.dot(x[:2] - base[:2], e), x[2])  # noqa: E731
    for w in np.linspace(0, 1, 17):
        pts = np.array([coord(p.point(0.5, v, w)) for v in np.linspace(0, 1, 30)])
        knot = any(abs(w - float(b)) < 1e-12 for b in p.breaks(2))
        ax.plot(pts[:, 0], pts[:, 1], color=FILLET if knot else MUTED, lw=1.1 if knot else 0.5)
    for v in np.linspace(0, 1, 9):
        pts = np.array([coord(p.point(0.5, v, w)) for w in np.linspace(0, 1, 60)])
        ax.plot(pts[:, 0], pts[:, 1], color=MUTED, lw=0.5)
    pts = np.array([coord(p.point(0.5, 1.0, w)) for w in np.linspace(0, 1, 80)])
    ax.plot(pts[:, 0], pts[:, 1], color=WALL, lw=1.8)
    ax.set_aspect("equal")
    ax.set_xlabel("distance across the parent (mm)")
    ax.set_ylabel("z (mm)")
    ax.text(0, -0.25, "iso-w lines (purple: span boundaries, knot w = 7/8) and iso-v lines;\n"
            "thick: treated wall v = 1 with its fillet r = 1 mm",
            transform=ax.transAxes, fontsize=7, color=MUTED, va="top")
    fig.suptitle("A NURBS parent: logical volume, knot spans, Bezier cells, design regions "
                 "(data: native cap edit, native_cap_edit.json)", fontsize=10, y=1.03)
    save(fig, out, "parent-spans-cells-regions.svg")


# --------------------------------------------------------------------------
# Figure 3: cap treatment, shared versus localized height (closed form)
# --------------------------------------------------------------------------


def figure_cap_height(out):
    L, a, b, H, z_base = 4.0, 1.0, 1.0, 3.0, 0.0  # mm
    z0, z1 = H - b, H

    def profile(t):
        q = 1 + t * t
        return 2 * a * t * t / q, z0 + 2 * b * t / q  # delta, z_f

    def maps(u, t, local):
        delta, zf = profile(t)
        zl = z0 + b * t
        sigma = 1 - u
        x = L * u + sigma * delta
        z = zl + sigma * (zf - zl) if local else zf
        return x, z

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
    for ax, local, title in (
        (axes[0], False, "(a) Shared height law (953b2a4, superseded)"),
        (axes[1], True, "(b) Localized height sigma = S/W (f807018)"),
    ):
        ax.set_title(title)
        # Lower span: the unchanged linear extrusion.
        for u in np.linspace(0, 1, 9):
            ax.plot([L * u, L * u], [z_base, z0], color=MUTED, lw=0.5)
        for z in np.linspace(z_base, z0, 5):
            ax.plot([0, L], [z, z], color=MUTED, lw=0.5)
        # Treatment span: iso-t (solid) and iso-u (thin) lines.
        for t in np.linspace(0, 1, 9):
            pts = np.array([maps(u, t, local) for u in np.linspace(0, 1, 60)])
            ax.plot(pts[:, 0], pts[:, 1], color=CUT, lw=0.8)
        for u in np.linspace(0, 1, 9):
            pts = np.array([maps(u, t, local) for t in np.linspace(0, 1, 60)])
            ax.plot(pts[:, 0], pts[:, 1], color=MUTED, lw=0.5)
        wall = np.array([maps(0, t, local) for t in np.linspace(0, 1, 80)])
        ax.plot(wall[:, 0], wall[:, 1], color=FILLET, lw=2.0)
        ax.plot([0, 0], [z_base, z0], color=WALL, lw=2.0)
        ax.plot([L, L], [z_base, z1], color=WALL, lw=2.0)
        ax.plot([a, L], [z1, z1], color=WALL, lw=2.0)
        # Protected side: where the iso-t lines meet u = 1.
        for t in np.linspace(0, 1, 9)[1:-1]:
            ax.plot([L], [maps(1, t, local)[1]], "o", color=PROTECTED if not local else CUT, ms=3)
        if local:
            ax.plot([a], [z1], "o", color=PROTECTED, ms=6)
            ax.annotate("only singular point of this section:\ncontact rail u = 0, t = 1",
                        xy=(a, z1), xytext=(1.3, 3.6), fontsize=7, color=PROTECTED,
                        arrowprops=dict(arrowstyle="->", color=PROTECTED, lw=0.8))
            ax.annotate("protected side u = 1: z = z_l(t), the\nneighbour's linear map (gauge q only)",
                        xy=(L, z0 + 0.5 * b), xytext=(0.6, -1.3), fontsize=7, color=CUT,
                        arrowprops=dict(arrowstyle="->", color=CUT, lw=0.8))
        else:
            ax.plot([a, L], [z1, z1], color=PROTECTED, lw=3.0, alpha=1.0)
            ax.annotate("dz/dt = 0 at t = 1 for every u:\nwhole cap face singular",
                        xy=(2.5, z1), xytext=(1.3, 3.6), fontsize=7, color=PROTECTED,
                        arrowprops=dict(arrowstyle="->", color=PROTECTED, lw=0.8))
            ax.annotate("u = 1: z = z_f(t), not the neighbour's z_l(t)\n(difference 3b/10 at t = 1/2): trace map changes",
                        xy=(L, maps(1, 0.5, False)[1]), xytext=(0.2, -1.3), fontsize=7, color=PROTECTED,
                        arrowprops=dict(arrowstyle="->", color=PROTECTED, lw=0.8))
        ax.text(0.05, z1 + 0.25, "cap", fontsize=7)
        ax.text(-0.1, 1.0, "treated wall u = 0", rotation=90, fontsize=7, ha="right", va="center")
        ax.set_aspect("equal")
        ax.set_xlim(-0.6, L + 0.4)
        ax.set_ylim(-1.6, 4.4)
        ax.set_xlabel("x (mm)")
    axes[0].set_ylabel("z (mm)")
    fig.suptitle(
        "Cap fillet in one parent, vertical section of a strip P = (L u, v), sigma = 1 - u "
        f"(L = {L:g} mm, a = b = {a:g} mm; schematic data from the closed-form maps of docs/math §4)",
        fontsize=9,
        y=1.0,
    )
    fig.text(0.5, -0.03,
             "Blue: iso-t lines of the treatment span; grey: iso-u lines and the unchanged lower span; purple: fillet q = 1 + t^2, "
             "delta = 2 a t^2 / q, z_f = z0 + 2 b t / q.",
             ha="center", fontsize=7, color=MUTED)
    save(fig, out, "cap-height-global-vs-local.svg")


# --------------------------------------------------------------------------
# Figure 4: local support of a native cap edit
# --------------------------------------------------------------------------


def figure_support(data, out):
    d = json.loads((data / "native_cap_edit.json").read_text())
    before = {p["id"]: p for p in d["before"]["parents"]}
    after = {p["id"]: p for p in d["after"]["parents"]}
    changed = set(d["changed"])
    identical = sorted(i for i in after if i not in changed and after[i] == before[i])
    assert len(identical) + len(changed) == len(after), "an unchanged parent differs"
    body = d["after"]
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    plan_view(ax, body, lambda k, p: CHANGED if p.id in changed else UNCHANGED)
    # Protected interfaces: between a changed and an unchanged parent.
    for i in body["interfaces"]:
        a, b = i["first"], i["second"]
        if (a["parent"] in changed) != (b["parent"] in changed) and a["axis"] != 2:
            p = Parent(after[a["parent"]])
            pts = side_polyline(p, a["axis"], a["upper"])
            ax.plot(pts[:, 0], pts[:, 1], color=PROTECTED, lw=3.0, zorder=6)
    # Treated contour: wall regions carrying a cap_fillet.
    for r in body["boundary_regions"]:
        if r["lineage"].get("role") == "cap_fillet":
            p = Parent(after[r["region"]["parent"]])
            pts = side_polyline(p, r["region"]["axis"], r["region"]["upper"])
            ax.plot(pts[:, 0], pts[:, 1], color=FILLET, lw=3.0, zorder=7)
    sb, sa = d["structure_before"], d["structure_after"]
    ax.set_title(
        "Native cap edit: fillet r = 1 mm on the top of the left hole (edit_cap)\n"
        f"changed {len(changed)} parents, byte-identical {len(identical)}, protected interfaces "
        f"{d['protected_interfaces']}, certified cells {d['certified_cells']}"
    )
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    handles = [
        Patch(color=CHANGED, label="support: parents edited (new w span, cells certified)"),
        Patch(color=UNCHANGED, label="outside the support: returned byte-identical"),
        Line2D([], [], color=FILLET, lw=3.0, label="treated contour (cap_fillet regions)"),
        Line2D([], [], color=PROTECTED, lw=3.0, label="protected interface (changed | unchanged)"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, frameon=False, fontsize=8)
    ax.text(0.0, -0.40,
            f"Body before: {sb['parents']} parents, {sb['spans']} spans, {sb['controls']} controls; after: "
            f"{sa['parents']} parents, {sa['spans']} spans, {sa['controls']} controls (same parent ids).\n"
            "Data: native_body then edit_cap on a 40 x 20 x 8 mm plate with two square holes "
            "(native_cap_edit.json, main d470934). Byte identity checked by this script.",
            transform=ax.transAxes, fontsize=7, color=MUTED, va="top")
    save(fig, out, "native-cap-support.svg")
    return len(changed), len(identical)


# --------------------------------------------------------------------------
# Figure 5: three-fillet vertex
# --------------------------------------------------------------------------


def circle_through(p1, p2, p3):
    ax_, ay = p1
    bx, by = p2
    cx, cy = p3
    d = 2 * (ax_ * (by - cy) + bx * (cy - ay) + cx * (ay - by))
    ux = ((ax_**2 + ay**2) * (by - cy) + (bx**2 + by**2) * (cy - ay) + (cx**2 + cy**2) * (ay - by)) / d
    uy = ((ax_**2 + ay**2) * (cx - bx) + (bx**2 + by**2) * (ax_ - cx) + (cx**2 + cy**2) * (bx - ax_)) / d
    return np.array([ux, uy]), math.hypot(ax_ - ux, ay - uy)


def corner_patch(case):
    """The cap_fillet region over the vertical fillet's arc, and the arc."""
    body = case["body"]
    p = Parent(body["parents"][0])
    best = None
    for r in body["boundary_regions"]:
        if r["lineage"].get("role") != "cap_fillet" or r["region"]["axis"] == 2:
            continue
        (s0, s1), (w0, w1) = [[ratio(a), ratio(b)] for a, b in r["region"]["domain"]]
        axis, upper = r["region"]["axis"], r["region"]["upper"]
        f = 1.0 if upper else 0.0

        def at(s, w, axis=axis, f=f):
            return p.point(f, s, w) if axis == 0 else p.point(s, f, w)

        pts = [at(s, 0.0)[:2] for s in (s0, (s0 + s1) / 2, s1)]
        chord = np.linalg.norm(pts[2] - pts[0])
        d1, d2 = pts[2] - pts[0], pts[1] - pts[0]
        sag = abs(d1[0] * d2[1] - d1[1] * d2[0]) / max(chord, 1e-12)
        if sag > 1e-6 and (best is None or chord < best[0]):
            best = (chord, at, (s0, s1), (w0, w1))
    _, at, (s0, s1), (w0, w1) = best
    centre, radius = circle_through(*[at(s, 0.0)[:2] for s in (s0, (s0 + s1) / 2, s1)])
    return at, (s0, s1), (w0, w1), centre, radius


def figure_vertex(data, out):
    d = json.loads((data / "cube_vertex.json").read_text())
    cases = {(int(c["vertical_radius_mm"]), int(c["cap_radius_mm"])): c for c in d["cases"]}
    H = 20.0
    fig = plt.figure(figsize=(11, 3.9))
    report = {}

    # (a) and (b): diagonal section of the treated surface over the arc.
    for col, key, title in ((1, (2, 1), "(a) R = 2, a = 1 mm: torus"), (2, (2, 2), "(b) R = a = 2 mm: sphere limit")):
        ax = fig.add_subplot(1, 3, col)
        R, a = key
        at, (s0, s1), (w0, w1), c, rho = corner_patch(cases[key])
        sm = (s0 + s1) / 2
        ws = np.linspace(w0, w1, 25)
        pts = np.array([at(sm, w) for w in ws])
        rad = np.linalg.norm(pts[:, :2] - c, axis=1)
        theta = np.linspace(0, math.pi / 2, 100)
        ax.plot(R - a + a * np.cos(theta), H - a + a * np.sin(theta), color=FILLET, lw=1.6,
                label="ideal: rho(theta) = R - a + a cos(theta)")
        ax.plot(rad, pts[:, 2], "o", color=INK, ms=2.5, label="kernel body, mid-arc, cap_fillet region")
        ax.plot([0, R], [H - a, H - a], color=MUTED, lw=0.6, ls=":")
        ax.plot([0, 0], [H - R - 0.3, H + 0.2], color=MUTED, lw=0.6, ls=":")
        ax.text(0.03, H - R - 0.25, "axis of the\nvertical arc", fontsize=7, color=MUTED)
        ax.set_xlabel("distance from the arc centre c (mm)")
        ax.set_ylabel("z (mm)")
        ax.set_title(title)
        ax.set_aspect("equal")
        ax.set_xlim(-0.3, R + 0.4)
        ax.set_ylim(H - R - 0.4, H + 0.4)
        # Distance to the sphere of centre (c, H - R) over the whole region.
        grid = [at(s, w) for s in np.linspace(s0, s1, 21) for w in np.linspace(w0, w1, 21)]
        dev = max(abs(np.linalg.norm(np.array([x[0] - c[0], x[1] - c[1], x[2] - (H - R)])) - R) for x in grid)
        report[key] = dict(arc_radius=rho, centre=c.tolist(), sphere_deviation=dev)
        if key == (2, 2):
            top = at(sm, w1)
            ax.annotate("arc side collapses to one point\nat the cap (declared contact rail)",
                        xy=(np.linalg.norm(top[:2] - c), top[2]), xytext=(0.5, H + 0.15), fontsize=7,
                        color=PROTECTED, arrowprops=dict(arrowstyle="->", color=PROTECTED, lw=0.8))
            ax.text(0.05, H - R + 0.1, f"max | |x - C| - R | over the region:\n{dev:.1e} mm (float evaluation)",
                    fontsize=7, color=MUTED)
        ax.legend(loc="upper left", fontsize=6.5, frameon=False, bbox_to_anchor=(0.0, -0.17))

    # (c) schematic: a > R refused.
    ax = fig.add_subplot(1, 3, 3)
    R, a = 1.0, 2.0
    theta = np.linspace(0, math.pi / 2, 200)
    rho = R - a + a * np.cos(theta)
    ax.plot(rho, H - a + a * np.sin(theta), color=PROTECTED, lw=1.6)
    ax.axvline(0, color=MUTED, lw=0.6, ls=":")
    k = np.argmin(abs(rho))
    ax.plot([rho[k]], [H - a + a * math.sin(theta[k])], "o", color=PROTECTED, ms=4)
    ax.text(-1.2, H - 1.2, "rho(theta) = 0 at an interior\nangle, then negative:\norientation reverses",
            fontsize=7, color=PROTECTED)
    ax.set_title("(c) a > R (R = 1, a = 2): refused (schematic)")
    ax.set_xlabel("rho(theta) (mm)")
    ax.set_ylabel("z (mm)")
    ax.set_aspect("equal")
    ax.set_xlim(-1.3, 1.3)
    ax.set_ylim(H - a - 0.3, H + 0.3)
    ax.text(0.0, -0.22, f"kernel refusal: {d['refusal_a_greater_than_r']}", transform=ax.transAxes,
            fontsize=6.5, color=MUTED, va="top")
    fig.suptitle("Three fillets at a cube vertex (cube 20 mm, vertical fillet R, whole top contour cap fillet a); "
                 "data: SectionHistory, cube_vertex.json, main d470934", fontsize=9, y=1.03)
    save(fig, out, "three-fillet-vertex.svg")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data", type=Path, default=ROOT / "docs/figures/kernel/data")
    parser.add_argument("--out", type=Path, default=ROOT / "docs/figures/kernel")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    figure_ring(args.data, args.out)
    figure_parent(args.data, args.out)
    figure_cap_height(args.out)
    changed, identical = figure_support(args.data, args.out)
    print(f"native cap edit: {changed} changed, {identical} byte-identical parents")
    for key, r in figure_vertex(args.data, args.out).items():
        print(f"cube R={key[0]} a={key[1]}: arc radius {r['arc_radius']:.6f} mm, centre "
              f"({r['centre'][0]:.6f}, {r['centre'][1]:.6f}), max distance to sphere(C, R) "
              f"{r['sphere_deviation']:.3e} mm")


if __name__ == "__main__":
    main()
