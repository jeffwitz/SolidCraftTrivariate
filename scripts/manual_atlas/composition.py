"""Generate the composed volume reference plates with Python's standard library."""

from math import cos, sin, pi
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / "docs/rtd/reference"
INK, GREEN, ORANGE = "#173b37", "#007961", "#ca501c"


def plate(name, title, labels, draw):
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="960" height="344" viewBox="0 0 960 344">',
        f"<title>{title}</title><style>text{{font-family:DejaVu Sans,sans-serif}}</style>",
        '<rect width="960" height="344" fill="#fffefa"/>',
    ]

    def text(x, y, label, size=17, color=INK):
        svg.append(
            f'<text x="{x}" y="{y}" text-anchor="middle" fill="{color}" '
            f'font-size="{size}">{label}</text>'
        )

    def line(points, color=GREEN, width=1.3, fill="none"):
        coords = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
        svg.append(
            f'<polyline points="{coords}" fill="{fill}" stroke="{color}" '
            f'stroke-width="{width}" stroke-linejoin="round"/>'
        )

    def dot(x, y):
        svg.append(f'<circle cx="{x}" cy="{y}" r="6" fill="{ORANGE}"/>')

    text(480, 31, title, 22)
    line([(24, 48), (936, 48)], "#ccddd6")
    for i, label in enumerate(labels):
        text((i + 0.5) * 960 / len(labels), 78, label, 19, GREEN)
    draw(line, text, dot)
    (OUT / f"composition-{name}.svg").write_text("\n".join(svg + ["</svg>\n"]))


def grids(line, text, dot):
    for stage, x in enumerate([160, 480, 800]):

        def point(u, v):
            y = v + (0.18 * (1 - u * u) if stage else 0)
            return x + 98 * (u + (0.38 * y * y if stage == 2 else 0)), 193 - 80 * y

        for i in range(-4, 5):
            for axis in (0, 1):
                seam = i == 0 and axis == 0 and stage
                line(
                    [
                        point(*([i / 4, j / 24][:: 1 if axis == 0 else -1]))
                        for j in range(-24, 25)
                    ],
                    ORANGE if seam else INK if abs(i) == 4 else GREEN,
                    4 if seam else 2 if abs(i) == 4 else 1,
                )
        dot(*point(0, 0.5))
        text(
            x,
            320,
            ["One marked address", "Two parents, one seam", "Same seam, new shape"][
                stage
            ],
        )


def metrics(line, text, dot):
    for i, x in enumerate([120, 360, 600, 840]):

        def point(t):
            a, b = cos(t), sin(t)
            return x + [64 * a, 80 * a, 86 * a, 64 * a + 36 * b * b][i], 193 - [
                64,
                80,
                46,
                64,
            ][i] * b

        line([point(j * pi / 64) for j in range(129)], GREEN, 3, "#d5eee4")
        for t in (0, pi / 2):
            line([point(t + pi), (x, 193), point(t)], INK, 2)
            dot(*point(t))
        text(
            x,
            318,
            ["Same radius", "Scaled radius", "Ellipse here", "Variable curvature"][i],
        )


def pocket(line, text, dot):
    # Right-hand lip, x-z section. The middle sample has radius vector (-.075, .1).
    def arc(t):
        return 355 - 160 * cos(t), 265 - 160 * sin(t)

    line(
        [
            (195, 294),
            (195, 265),
            *[arc(i * pi / 128) for i in range(65)],
            (440, 105),
            (440, 294),
            (195, 294),
        ],
        "none",
        0,
        "#d5eee4",
    )
    line([(195, 294), *[arc(i * pi / 128) for i in range(65)], (440, 105)], GREEN, 4)
    line([(195, 265), (355, 265), (355, 105)], INK)
    text(110, 150, "Pocket")
    text(285, 291, "R = 0.125 mm")
    for (x, y), label, dx, dz in zip(
        [(195, 265), (259, 137), (355, 105)], "ABC", [-20, -23, 0], [5, -6, -8]
    ):
        dot(x, y)
        text(x + dx, y + dz, label)
    for i, (x, z) in enumerate([(7, 7.875), (7.05, 7.975), (7.125, 8)]):
        delta = 0.001 * x * (10 - x) * 25 * z * (8 - z)
        y = 135 + i * 63
        text(530, y + 6, "ABC"[i])
        line([(560, y), (830, y)], "#d5eee4", 14)
        line([(560, y), (560 + 450 * delta, y)], ORANGE, 14)
        text(888, y + 6, f"{delta:.4f}")
    text(735, 318, "Horizontal shift in µm   /   scale 0 to 0.6")


def radii(line, text, dot):
    # Radial/axial section, 640 pixels per mm. The sharp corner is the origin.
    def point(x, r, angle):
        return x + 640 * r * (1 - cos(angle)), 105 + 640 * r * (1 - sin(angle))

    def arc(x, r, color, width):
        line([point(x, r, j * pi / 160) for j in range(81)], color, width)

    for x in (132, 612):
        line([(x, 302), (x, 105), (x + 221, 105)], "#bacdc7", 1.5)
        line([(x, 302), (x, 265)], INK, 3)
        line([(x + 160, 105), (x + 221, 105)], INK, 3)
        text(x - 54, 175, "Wall")
        text(x + 192, 131, "Top")
    for j in range(9):
        arc(612, 0.125 + j * 0.015625, "#73ab9c", 1.4)
        line([point(612, r, j * pi / 16) for r in (0.125, 0.25)], GREEN)
    for x in (132, 612):
        arc(x, 0.125, GREEN, 4)
        arc(x, 0.25, ORANGE, 4)
    for t in (0, pi / 4, pi / 2):
        a, b = [point(132, r, t) for r in (0.125, 0.25)]
        line([a, b], INK, 2)
        line(
            [
                (b[0] - 10 * sin(t) - 5 * cos(t), b[1] - 10 * cos(t) + 5 * sin(t)),
                b,
                (b[0] - 10 * sin(t) + 5 * cos(t), b[1] - 10 * cos(t) - 5 * sin(t)),
            ],
            INK,
            2,
        )
        dot(*b)
    text(310, 213, "r = 0.125 mm", 17, GREEN)
    text(310, 244, "r = 0.250 mm", 17, ORANGE)
    text(240, 326, "Same angle on both arcs")
    text(720, 326, "Only the highlighted band is swept")


if __name__ == "__main__":
    plate(
        "map",
        "Follow a material point through two maps",
        ["Parameter grid", "Native shape G", "After H acts on G"],
        grids,
    )
    plate(
        "metric",
        "What happens to a circular section?",
        ["Rigid motion", "Uniform scale", "Unequal stretch", "Free deformation"],
        metrics,
    )
    plate(
        "lip",
        "Blind pocket   /   right lip at y = 5 mm",
        ["Original section", "Movement to the right"],
        pocket,
    )
    plate(
        "radius",
        "Changing a design radius   /   section through the pocket axis",
        ["Moving contact points", "Material removed by the edit"],
        radii,
    )
