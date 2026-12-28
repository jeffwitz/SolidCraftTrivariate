"""Draw the exact finest grid in a vertical section through each tool."""

from pathlib import Path
import numpy as np
from level_body import dims
from level_trace import grids
from level_sites import probes


def block(x, y, w, h, fill):
    return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}"/>'


def section(k, aligned, dx, dy):
    d = dims(k)
    height = d["H"] + d["h"]
    base, top = grids(d, 8, aligned)
    t = np.linspace(0, 1, 5)
    lower = d["H"] * (1 - (1 - t) ** 2)
    upper = d["H"] + d["h"] * t**2
    mid = sum(d["foot"][1]) / 2
    output = []
    for rect in d["boxes"]:
        (a, b), (c, e), (lo, hi) = rect
        if not c < mid < e:
            continue
        xs = top[0] if lo else base[0]
        zs = upper if lo else lower
        output.append(
            block(a, height - hi, b - a, hi - lo, "#bde6dc" if lo else "#deebf5")
        )
        mesh = "".join(
            f"M{float(x)} {height - lo}V{height - hi}" for x in xs if a <= x <= b
        )
        mesh += "".join(f"M{a} {height - z:.4f}H{b}" for z in zs)
        output.append(
            f'<path d="{mesh}" stroke="#40728a" stroke-width=".054" fill="none"/>'
        )
        if lo:
            output.append(
                f'<path d="M{a} {height - lo}H{b}" stroke="#057867" stroke-width=".21"/>'
            )
    (x, u), _ = d["foot"]
    z = height - d["load_z"]
    output.append(f'<path d="M{x} {z}H{u}" stroke="#bf4515" stroke-width=".23"/>')
    for s in np.linspace(x + 1, u - 1, 7):
        output.append(
            f'<path d="M{s} {z - 3}v2.55m-.38 -.65 .38 .65 .38 -.65" fill="none" stroke="#bf4515" stroke-width=".145"/>'
        )
    return f'<g transform="translate({dx} {dy}) scale(10)">{"".join(output)}</g>'


def plan(k, dx, dy):
    d = dims(k)
    (x, u), (y, v) = d["foot"]
    inside = "#c7e9df"
    outside = "#e4eef6"
    if k == "boss":
        inside, outside = outside, inside
    content = block(0, 0, d["L"], d["D"], inside)
    content += block(x, d["D"] - v, u - x, v - y, outside)
    content += f'<rect x="{x}" y="{d["D"] - v}" width="{u - x}" height="{v - y}" fill="none" stroke="#bf4515" stroke-width=".24"/>'
    for j, (px, py, _) in enumerate(probes(k)):
        if j < 12 or j >= 24:
            color = "#006957" if j < 12 else "#305b92"
            content += f'<circle cx="{px}" cy="{d["D"] - py}" r=".53" fill="{color}"/>'
    return f'<g transform="translate({dx} {dy}) scale(6.7)">{content}</g>'


def page():
    panels = []
    for k, dx, title in [("pocket", 30, "Blind pocket"), ("boss", 560, "Raised boss")]:
        panels.extend(
            [
                f'<text x="{dx}" y="42" font-size="24" font-weight="bold">{title}</text>',
                section(k, False, dx, 115),
                section(k, True, dx, 346),
                plan(k, dx + 78, 570),
            ]
        )
        for y, caption in [
            (72, "Nested · base grid unchanged"),
            (303, "Aligned · tool cuts extended through the base"),
            (541, "Probe locations in plan"),
        ]:
            panels.append(f'<text x="{dx}" y="{y}" font-size="17">{caption}</text>')
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1070 878">
    <rect width="1070" height="878" fill="white"/>
    <g font-family="sans-serif" fill="#163746">
    {"".join(panels)}
    <text x="30" y="827" font-size="16">Orange · pressure footprint (252 N). Green · joint, sampled on both sides in height.</text>
    <text x="30" y="853" font-size="16">Blue · exposed material, sampled below the shoulder. The entire left face is clamped.</text>
    </g></svg>"""


if __name__ == "__main__":
    Path("levels.svg").write_text(page())
