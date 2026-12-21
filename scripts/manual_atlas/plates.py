"""Generate mathematical plates from analytical maps. Standard library only."""

import argparse
from fractions import Fraction
from html import escape
from math import cos, sin, pi, log10, sqrt
from pathlib import Path

OUT = Path("docs/rtd/_static/atlas")
INK = "#173b37"
MUTE = "#486d63"
GREEN = "#17745e"
GOLD = "#cb632a"
MINT = "#d3ede1"
PALE = "#f9dfc9"
LIGHT = "#afcec2"
PAPER = "#fffefa"
series = {}


class Plate:
    def __init__(self, name, title, labels, h=348):
        series[name] = self
        self.svg = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="960" height="{h}" viewBox="0 0 960 {h}" role="img"><title>{escape(title)}</title>',
            "<style>text{font-family:DejaVu Sans,sans-serif}path{stroke-linejoin:round;stroke-linecap:round}</style>",
        ]
        self.box(0, 0, 960, h, PAPER)
        self.text(24, 33, title, 22, INK, "start", 700)
        self.line([(24, 51), (936, 51)], LIGHT, 1)
        self.centers = []
        for i, label in enumerate(labels):
            x = 960 * (i + 0.5) / len(labels)
            self.centers.append(x)
            self.text(x, 83, label, 17, GREEN, weight=700)
            if i:
                self.line(
                    [(2 * x * i / (2 * i + 1), 69), (2 * x * i / (2 * i + 1), h - 22)],
                    "#dee5dd",
                    1,
                )

    def line(self, pts, col=INK, width=2, fill="none", dash=False):
        d = "M" + " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        if fill != "none":
            d += "Z"
        opt = ' stroke-dasharray="6 6"' if dash else ""
        self.svg.append(
            f'<path d="{d}" fill="{fill}" stroke="{col}" stroke-width="{width}"{opt}/>'
        )

    def box(self, x, y, w, h, fill=MINT, stroke="none", width=1.5):
        self.svg.append(
            f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}" stroke="{stroke}" stroke-width="{width}"/>'
        )

    def dot(self, x, y, r=5, color=GOLD):
        self.svg.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{color}"/>')

    def text(self, x, y, label, size=16, color=MUTE, align="middle", weight=400):
        self.svg.append(
            f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" text-anchor="{align}" font-weight="{weight}">{escape(label)}</text>'
        )

    def curve(self, f, c=GREEN, w=2, n=60):
        self.line([f(i / n) for i in range(n + 1)], c, w)

    def grid(self, f, n=8, borders=(INK, INK)):
        for i in range(n + 1):
            edge = i in (0, n)
            w = 2.4 if edge else 1.25
            self.curve(lambda t: f(i / n, t), borders[0] if edge else GREEN, w, 32)
            self.curve(lambda t: f(t, i / n), borders[1] if edge else GREEN, w, 32)

    def save(self):
        return "\n".join(self.svg + ["</svg>", ""])


def scale_and_shape():
    p = Plate(
        "scale-and-shape",
        "Size and shape of three affine cells   /   same scale",
        ["A    Unit cube", "B    Half-size cube", "C    Thin slab"],
        h=390,
    )
    half = Fraction(1, 2)
    cells = [(1, 1, 1), (half, half, half), (2, Fraction(1, 32), 2)]
    for x, lengths in zip(p.centers, cells, strict=True):
        a, b, c = lengths
        width, height = float(a) * 130, float(b) * 130
        left, top = x - width / 2, 185 - height / 2
        ratio = Fraction(max(lengths), min(lengths))
        ink, fill = (GREEN, MINT) if ratio == 1 else (GOLD, PALE)
        p.box(left, top, width, height, fill, ink, 1.4)
        for k in (0.25, 0.5, 0.75):
            X, Y = left + k * width, top + k * height
            p.line([(X, top), (X, top + height)], ink, 1)
            if height > 12:
                p.line([(left, Y), (left + width, Y)], ink, 1)
        p.text(x, 290, f"{a}  ×  {b}  ×  {c}", 18, INK)
        p.text(x, 326, f"det J = {a * b * c}", 17)
        p.text(x, 357, f"κ₂(J) = {ratio}", 19, ink, weight=700)


def maps():
    p = Plate(
        "cube",
        "One cube, two coordinate systems",
        ["Identity", "Compressed grid", "Jacobian along v = 0"],
    )
    for i, x in enumerate(p.centers[:2]):
        p.box(x - 90, 108, 180, 180, MINT)
        p.grid(
            lambda u, v: (
                x - 90 + 180 * (u * u + u * (1 - u) * v if i else u),
                288 - 180 * v,
            )
        )
        p.dot(x - 90, 288)
        p.text(x, 326, ["x = u", "x = u² + u(1 − u)v"][i])
    p.line([(689, 107), (689, 288), (914, 288)])
    p.line([(689, 198), (914, 198)], GREEN, 3)
    p.line([(689, 288), (914, 108)], GOLD, 3)
    for i in range(3):
        p.text(670, 293 - 90 * i, str(i))
    p.text(906, 184, "1", 16, GREEN)
    p.text(868, 123, "2u", 16, GOLD)
    p.text(800, 326, "u   ·   0 to 1")
    p = Plate(
        "disk",
        "A square mapped onto a disk",
        ["Parameter square", "Tangency at four corners", "Extruded singular rails"],
    )

    def disk(u, v):
        a, b = 2 * u - 1, 2 * v - 1
        return a * sqrt(1 - b * b / 2), b * sqrt(1 - a * a / 2)

    for i, x in enumerate(p.centers):

        def f(u, v):
            if i == 0:
                return x - 88 + 176 * u, 286 - 176 * v
            a, b = disk(u, v)
            return (x + 97 * a, 198 - 97 * b) if i == 1 else (x + 108 * a, 145 - 39 * b)

        n = 8
        if i == 2:
            # Traverse the visible half of the same three parameter edges.
            # Sample each grid interval with the same chords as Plate.grid.
            def rim(k, count):
                t = k / count - 0.5
                return f(max(0, min(1, t)), max(-t, t - 1, 0))

            front = [rim(k, 32) for k in range(65)]
            p.line([(a, b + 105) for a, b in front] + front[::-1], INK, 2, MINT)
            for depth in (35, 70):
                p.line([(a, b + depth) for a, b in front], GREEN, 1)
            for k in range(1, 2 * n):
                if k in (n // 2, 3 * n // 2):
                    continue  # The two front corners are highlighted below.
                a, b = rim(k, n)
                p.line([(a, b), (a, b + 105)], GREEN, 1.25)
        p.grid(f, n, ("#2164ac", "#872e70"))
        for u in [0, 1]:
            for v in [0, 1]:
                a, b = f(u, v)
                if i == 2:
                    p.line([(a, b), (a, b + 105)], GOLD, 3, dash=bool(v))
                p.dot(round(a, 2), round(b, 2))
                label = (("D", "A"), ("C", "B"))[u][v]
                dx, dy = (9, 20) if i == 2 and not v else (15, 7)
                p.text(
                    a + (2 * u - 1) * dx,
                    b + (1 - 2 * v) * dy + 5,
                    label,
                    15,
                    INK,
                    weight=700,
                )
        p.text(
            x,
            327,
            [
                "Independent edge directions",
                "One tangent line per corner",
                "Dashed rails lie behind",
            ][i],
        )
    p = Plate(
        "duffy",
        "Two changes of variables for one edge",
        ["Square in (s, t)", "Two triangular sectors", "Integration points"],
    )
    for i, x in enumerate(p.centers):

        def f(s, t):
            return (x - 92 + 184 * s, 289 - 184 * t)

        p.box(x - 92, 105, 184, 184, MINT, INK)
        if not i:
            p.grid(f)
        else:
            p.line([f(0, 0), f(1, 1), f(1, 0)], INK, 1.5, PALE)
            for j in range(1, 9):
                a = j / 8
                if i == 1:
                    p.line([f(0, 0), f(1, a)], GOLD, 1.3)
                    p.line([f(0, 0), f(a, 1)], GREEN, 1.3)
            if i == 2:
                for r in [0.0694318442, 0.3300094782, 0.6699905218, 0.9305681558]:
                    for a in [0.0694318442, 0.3300094782, 0.6699905218, 0.9305681558]:
                        p.dot(*f(r, r * a), 3.7, GOLD)
                        p.dot(*f(r * a, r), 3.7, GREEN)
        p.dot(*f(0, 0), 5, INK)
        p.text(
            x,
            326,
            [
                "Rail seen end-on at (0, 0)",
                "(r, ra) and (ra, r)",
                "4 × 4 Gauss points per sector",
            ][i],
        )


def classes():
    p = Plate("classes", "Where does the determinant vanish?", [], 520)
    for i, label in enumerate(
        [
            "Regular",
            "Simple edge",
            "Simple vertex",
            "Simple pole",
            "Quadratic pole",
            "Mixed sectors",
        ]
    ):
        x = 160 + 320 * (i % 3)
        y = 165 + 209 * (i // 3)

        def f(u, v, w):
            return x + 82 * u - 54 * v - 14, y + 29 * u + 41 * v - 85 * w

        for pts, c in [
            ([(0, 1, 1), (1, 1, 1), (1, 1, 0), (0, 1, 0)], MINT),
            ([(1, 0, 1), (1, 1, 1), (1, 1, 0), (1, 0, 0)], "#94c9b8"),
            ([(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)], "#edf6ed"),
        ]:
            p.line([f(*q) for q in pts], INK, 1.8, c)
        a, b = f(1, 1, 1)
        if i in [1, 3, 4, 5]:
            p.line([(a, b), f(1, 1, 0)], GOLD, 6)
        if i == 2:
            p.dot(a, b, 8)
        if i == 5:
            p.line([(a, b), f(0, 1, 1)], GOLD, 6)
        if i in [3, 4]:
            p.line([(x + 34, y + 28), (x + 63, y + 28)], GOLD)
            p.dot(x + 68, y + 28, 7)
        p.text(x, y + 97, label, 18, INK, weight=700)
        p.text(
            x,
            y + 120,
            [
                "D > 0",
                "D ∼ s + t",
                "D ∼ s + t + u",
                "One point · linear zero",
                "One point · quadratic zero",
                "Ordered corner bounds",
            ][i],
            15,
        )


def integration():
    p = Plate(
        "pole",
        "A collapsed edge carries one displacement",
        ["Three parameter nodes", "A single physical point", "Constrained Q2 trace"],
    )
    p.box(65, 118, 190, 154, MINT)
    p.grid(lambda u, v: (65 + 190 * u, 272 - 154 * v), 8)
    for i in range(3):
        p.dot(65, 118 + 77 * i, 6)
        p.text(43, 124 + 77 * i, ["A", "B", "C"][i])
    p.grid(lambda u, v: (364 + 222 * u, 195 + 165 * (v - 0.5) * u), 8)
    p.dot(364, 195, 6)
    p.text(160, 319, "A, B and C on one edge")
    p.text(480, 319, "X(A) = X(B) = X(C)")
    for i in range(3):
        p.line([(710, 135 + i * 60), (800, 195)], GREEN, 2)
        p.dot(710, 135 + i * 60)
        p.text(688, 141 + i * 60, "ABC"[i])
    p.dot(800, 195, 9, INK)
    p.line([(803, 195), (909, 195)], INK, 3)
    p.text(857, 181, "one DOF", 15)
    p.text(800, 319, "Per displacement component")
    p = Plate(
        "sectors",
        "Ordering distances near a corner",
        [
            "Largest of three distances",
            "One of three pyramids",
            "Order the remaining pair",
        ],
    )
    for i, x in enumerate(p.centers):

        def f(a, b, c):
            return x + 115 * a - 72 * b - 20, 210 + 35 * a + 46 * b - 107 * c

        o = f(0, 0, 0)
        q = [f(1, 0, 0), f(1, 1, 0), f(1, 1, 1), f(1, 0, 1)]
        for a, b in [
            (o, f(0, 1, 0)),
            (o, f(0, 0, 1)),
            (f(0, 1, 0), q[1]),
            (f(0, 0, 1), q[3]),
            (f(0, 0, 1), f(0, 1, 1)),
            (f(0, 1, 1), q[2]),
            (f(0, 1, 1), f(0, 1, 0)),
        ]:
            p.line([a, b], LIGHT, 2, dash=i > 0)
        p.line(q, INK, 2, MINT)
        if i == 0:
            p.line([o, q[0], q[3], f(0, 0, 1)], INK, 2, PALE)
            p.line([o, q[0], q[1], f(0, 1, 0)], INK, 2, "#a6d6c6")
        else:
            p.line([o, q[2], q[3]], GREEN, 2, MINT)
            p.line([o, q[1], q[2]], GREEN, 2, "#a6d6c6")
            p.line([o, q[0]], MUTE, 1.4, dash=True)
            if i == 2:
                p.line([q[0], q[1], q[2]], GOLD, 2, PALE)
                p.line([o, q[2]], GOLD, 3)
        p.dot(*o, 6)
        p.text(
            x,
            327,
            [
                "Local origin in orange",
                "(r, ra, rb)   ·   factor r²",
                "(r, rs, rst)   ·   factor r²s",
            ][i],
        )
    p = Plate("sensitivity", "Filleted pocket   /   stiffness sensitivity", [], 346)
    for i in range(10):
        x = 254 + 71 * i
        p.line([(x, 75), (x, 282)], LIGHT, 1)
        p.text(x, 304, "1" if i == 9 else f"1e−{9 - i}", 14)
    for i, (tag, v) in enumerate(
        [
            ("Tensor q8", 0.031078),
            ("Tensor q12", 0.014847),
            ("Duffy q8", 1.1533e-6),
            ("Duffy q12", 2.2836e-9),
        ]
    ):
        y = 99 + i * 52
        c = GOLD if i < 2 else GREEN
        p.text(24, y + 5, tag, 17, INK, "start", 700)
        x = 254 + 71 * (9 + log10(v))
        p.line([(254, y), (x, y)], c, 6)
        p.dot(x, y, 7, c)
        p.text(x + 14, y + 5, f"{v:.4g}", 16, INK, "start")
    p.text(
        564,
        333,
        "Relative Frobenius difference from Duffy q16   ·   logarithmic scale",
        15,
    )


def fields():
    p = Plate(
        "basis",
        "Quadratic basis functions on two spans",
        ["Single interior knot   ·   C¹", "Double interior knot   ·   C⁰"],
    )
    for j, x in enumerate(p.centers):
        knots = [0] * 3 + [0.5] * (j + 1) + [1] * 3

        def basis(i, n, t):
            a, b = knots[i], knots[i + n + 1]
            if n == 0:
                return int(a <= t < b)
            left, r = knots[i + n] - a, b - knots[i + 1]
            return ((t - a) * basis(i, n - 1, t) / left if left else 0) + (
                (b - t) * basis(i + 1, n - 1, t) / r if r else 0
            )

        p.line([(x - 186, 106), (x - 186, 270), (x + 186, 270)])
        p.line([(x, 106), (x, 270)], MUTE, 1.5, dash=True)
        for i, col in enumerate([INK, GREEN, GOLD, "#398898", "#714962"][: 4 + j]):
            p.curve(
                lambda t: (
                    x - 186 + 372 * t,
                    270 - 160 * basis(i, 2, min(t, 1 - 1e-14)),
                ),
                col,
                3,
                120,
            )
        for i, k in enumerate(["0", "½", "1"]):
            p.text(x - 186 + 186 * i, 293, k)
        p.text(
            x,
            327,
            f"{4 + j} functions   ·   [0, 0, 0, " + ("½, " * (j + 1)) + "1, 1, 1]",
        )
    p = Plate(
        "mark",
        "Local refinement by bulk marking",
        [
            "Squared indicators",
            "Shortest prefix for θ = 0.6",
            "Refine the selected cells",
        ],
    )
    for j, x in enumerate(p.centers):
        for i, v in enumerate([5, 2, 1, 1, 1, 0]):
            a = x - 114 + 76 * (i % 3)
            b = 122 + (i // 3) * 76
            p.box(a, b, 76, 76, PALE if i < 2 else MINT, INK)
            if j == 0:
                p.text(a + 38, b + 46, str(v), 22, INK)
            elif j == 1 and i < 2:
                p.text(a + 38, b + 46, str(v), 22, GOLD, weight=700)
            elif j == 2 and i < 2:
                p.line([(a + 38, b), (a + 38, b + 76)])
                p.line([(a, b + 38), (a + 76, b + 38)])
        p.text(x, 320, ["Total = 10", "5 < 6 ≤ 5 + 2", "Section of a 3D refinement"][j])
    p = Plate(
        "jets",
        "What does the field share across the seam?",
        ["C⁰   ·   common value", "C¹   ·   common slope", "C²   ·   common curvature"],
    )
    for i, x in enumerate(p.centers):
        p.line([(x, 109), (x, 286)], LIGHT, 2, dash=True)
        for sign, c in [(-1, GREEN), (1, GOLD)]:
            p.curve(
                lambda t: (
                    x + sign * t * 117,
                    202
                    - 47 * sign * t
                    + 56 * t ** (1 + i) * (-1 if sign < 0 and i == 1 else 1),
                ),
                c,
                4,
            )
        p.dot(x, 202, 5, INK)
        p.text(
            x,
            322,
            ["A kink can remain", "Curvature can jump", "Third derivatives may jump"][
                i
            ],
        )


def diagnostics():
    p = Plate(
        "fold",
        "Strict positivity, boundary contact and reversal",
        ["Regular", "Singular at the boundary", "Folded"],
    )
    for i, x in enumerate(p.centers):
        p.grid(
            lambda u, v: (x - 101 + 202 * [u, u * u, 2 * u * u - u][i], 277 - 159 * v),
            8,
        )
        if i == 2:
            p.box(x - 126.25, 118, 25.25, 159, PALE, GOLD)
            for k in range(9):
                p.line(
                    [(x - 126.25, 118 + 159 * k / 8), (x - 101, 118 + 159 * k / 8)],
                    GOLD,
                    1,
                )
        if i == 1:
            p.line([(x - 101, 118), (x - 101, 277)], GOLD, 4)
        p.text(x, 321, ["x = u", "x = u²", "x = 2u² − u"][i])
    p = Plate(
        "bernstein",
        "A negative control value can bound a positive curve",
        ["One quadratic Bézier span", "Same curve after splitting at ½"],
    )
    for i, x in enumerate(p.centers):

        def f(t, y):
            return (x - 182 + 364 * t, 238 - 110 * y)

        p.line([f(0, 0), f(1, 0)], MUTE, 1.4, dash=True)
        p.text(x - 201, 243, "0")
        pts = (
            [f(0, 1), f(0.5, -0.4), f(1, 1)]
            if i == 0
            else [f(0, 1), f(0.25, 0.3), f(0.5, 0.3), f(0.75, 0.3), f(1, 1)]
        )
        p.line(pts, GOLD, 2)
        p.curve(lambda t: f(t, 1 - 2.8 * t * (1 - t)), GREEN, 4)
        for q in pts:
            p.dot(*q, 5)
        p.text(
            x,
            324,
            ["Coefficients   1, −0.4, 1", "Each child has minimum coefficient 0.3"][i],
        )


def construction():
    p = Plate(
        "fitted",
        "Wing and core   /   longitudinal section",
        ["Partial trace", "Fitted partition"],
    )
    for j, x in enumerate(p.centers):
        a, b = x - 202, x + 202
        left, r = a + 268, a + 336

        def lower(u):
            return 248 - 30 * (u - a) / 404

        def upper(u):
            return lower(u) - 40

        p.box(left, 168, r - left, 120, MINT, INK)
        for start, end in [(a, left), (r, b)]:
            p.line(
                [
                    (start, lower(start)),
                    (end, lower(end)),
                    (end, upper(end)),
                    (start, upper(start)),
                ],
                INK,
                2,
                PALE,
            )
        for u in [left, r]:
            p.line([(u, lower(u)), (u, upper(u))], GOLD, 5)
        if j:
            for f in [upper, lower]:
                p.line([(left, f(left)), (r, f(r))], GREEN, 2)
        p.text(left + 34, 151, "Core")
        p.text(a + 115, 169, "3 mm rise", 16, GOLD)
        p.text(
            x, 325, ["10 charts   ·   partial joins", "22 charts   ·   full joins"][j]
        )
    p = Plate(
        "cuts",
        "Subtraction in an axial section",
        ["Blind pocket", "Through hole", "Two overlapping cuts"],
    )
    for i, x in enumerate(p.centers):
        p.box(x - 117, 132, 234, 140, MINT, INK)
        p.box(x - 49, 112, 98, [101, 181, 101][i], PALE, GOLD)
        if i == 2:
            p.box(x - 130, 175, 149, 58, PALE, GOLD)
            p.box(x - 49, 175, 68, 38, GOLD)
        p.text(x, 322, ["Floor remains", "Both caps open", "Remove overlap once"][i])
    p = Plate(
        "round",
        "One exterior edge   /   normal sections",
        ["Sharp edge", "Equal setbacks", "Circular fillet"],
    )
    for i, x in enumerate(p.centers):
        a, b = x + 89, 121
        p.line([(a - 180, b), (a, b), (a, b + 165)], GOLD, 2, dash=True)
        arc = (
            [(a, b)]
            if not i
            else [
                (a - 84 + 84 * sin(t * pi / 2), b + 84 - 84 * cos(t * pi / 2))
                for t in ([0, 1] if i == 1 else [k / 40 for k in range(41)])
            ]
        )
        p.line([(a - 180, b), *arc, (a, b + 165), (a - 180, b + 165)], INK, 2, MINT)
        if i:
            p.line(arc, GOLD, 4)
        if i == 2:
            p.line([(a - 84, b), (a - 84, b + 84), (a, b + 84)], GREEN, 1.6, dash=True)
            p.dot(a - 84, b + 84, 4, GREEN)
            p.text(a - 98, b + 47, "R", 16, INK)
        p.text(
            x,
            323,
            ["Original stock", "Straight connecting segment", "Tangent to both walls"][
                i
            ],
        )
    p = Plate(
        "maps",
        "Tensor product   /   bending a section",
        [
            "Unit parameter square",
            "Control polygon and directions",
            "Mapped coordinate lines",
        ],
    )
    for i, x in enumerate(p.centers):

        def f(u, v):
            if i == 0:
                return x - 87 + 174 * u, 283 - 174 * v
            return x - 101 + 202 * u, 287 - 115 * v - 260 * u * (1 - u)

        if i == 1:
            for v in [0, 1]:
                a, b = f(0, v), f(1, v)
                m = (x, a[1] - 130)

                # Compress the control view vertically to include the middle pole.
                def remap(xy):
                    return (xy[0], 110 + (xy[1] - 42) * 0.7)

                p.line(list(map(remap, [a, m, b])), GOLD, 1.6)
                for q in [a, m, b]:
                    p.dot(*remap(q))
                p.curve(lambda t: remap(f(t, v)), GREEN, 3)
        else:
            p.grid(f)
        p.text(
            x, 326, ["u →     v ↑", "Quadratic in u, linear in v", "Extrude along w"][i]
        )


def examples():
    p = Plate(
        "circle",
        "One quarter circle, two parameter speeds",
        ["Weights   1, 1, 2", "Weights   1, √2/2, 1"],
    )
    for j, x in enumerate(p.centers):
        a, b = x - 87, 286

        def f(t):
            return (a + 172 * cos(t * pi / 2), b - 172 * sin(t * pi / 2))

        p.line([(a, b - 172), (a, b), (a + 172, b)], LIGHT)
        p.line([(a, b - 172), (a + 172, b - 172), (a + 172, b)], MUTE, 1.5, dash=True)
        p.curve(f, GREEN, 3)
        w, h = (1, 2) if j == 0 else (sqrt(0.5), 1)
        for k in range(9):
            t = k / 8
            A, B, C = (1 - t) ** 2, 2 * w * (1 - t) * t, h * t * t
            u, v = a + 172 * (A + B) / (A + B + C), b - 172 * (B + C) / (A + B + C)
            if k == 4:
                p.line([(a, v), (u, v), (u, b)], GOLD, 1.6, dash=True)
                p.text(u + 39, v + 22, "½", 18, GOLD, weight=700)
            p.dot(u, v, 6 if k == 4 else 3.5, GOLD if k == 4 else INK)
        p.text(x, 326, ["t = ½   →   (3/5, 4/5)", "t = ½   →   (√2/2, √2/2)"][j])
    p = Plate(
        "study",
        "Native study   /   axial section in millimetres",
        ["Stock   10 × 10 × 8", "Left lip   ·   enlarged", "Boundary conditions"],
        400,
    )
    for i, x in enumerate(p.centers):
        if i == 1:
            p.box(x - 114, 128, 112, 112, PALE)
            p.line(
                [(x - 123, 128)]
                + [
                    (x - 114 + 112 * sin(t * pi / 80), 240 - 112 * cos(t * pi / 80))
                    for t in range(41)
                ]
                + [(x - 2, 302), (x - 123, 302)],
                INK,
                2,
                MINT,
            )
            p.line([(x - 114, 128), (x - 114, 240), (x - 2, 240)], GREEN, 2, dash=True)
            p.curve(
                lambda t: (
                    x - 114 + 112 * sin(t * pi / 2),
                    240 - 112 * cos(t * pi / 2),
                ),
                GOLD,
                4,
            )
            p.text(x + 13, 221, "R 0.125", 17, GOLD, "start")
            p.dot(x - 114, 240, 4, GREEN)
            p.text(x, 369, "Tangent to cap and wall")
            continue

        def xy(u, v):
            return x + 24 * u, 338 - 24 * v

        arc = [
            xy(-2.125 + 0.125 * sin(k * pi / 40), 7.875 + 0.125 * cos(k * pi / 40))
            for k in range(21)
        ]
        pts = [xy(-5, 0), xy(-5, 8), *arc, xy(-2, 5.5)]
        p.line(pts + [(2 * x - u, v) for u, v in reversed(pts)], INK, 2, MINT)
        if i == 0:
            p.line([xy(-2, 5.5), xy(2, 5.5)], GOLD, 3)
            p.text(x, 128, "Ø 4")
            p.text(x, 185, "2.5", 16, GOLD)
            p.text(x, 369, "Floor at z = 5.5")
        else:
            for a in [-4.6, -3.6, -2.6, 2.6, 3.6, 4.6]:
                u, v = xy(a, 8)
                p.line([(u, v), (u + 6, v - 38)], GOLD, 2.5)
                p.line([(u - 1, v - 30), (u + 6, v - 38), (u + 10, v - 27)], GOLD, 2)
            for k in range(20):
                u = x - 120 + 12 * k
                p.line([(u, 338), (u - 7, 348)], GREEN, 2)
            p.text(x, 369, "Base fixed   ·   top traction")
    p = Plate(
        "coupling",
        "Temporary conformation at a T-junction",
        ["Native parents", "Integration view", "Q2 trace nodes"],
    )
    for i, x in enumerate(p.centers):
        p.box(x - 116, 109, 116, 174, MINT, INK)
        for j in [0, 1]:
            p.box(x, 109 + 87 * j, 116, 87, PALE, INK)
        if i:
            p.line([(x - 116, 196), (x, 196)], GREEN, 2, dash=True)
        if i == 2:
            for k in range(5):
                p.dot(x, 109 + 43.5 * k, 5, GOLD)
        p.text(
            x,
            322,
            [
                "3 parents   ·   one partial side",
                "4 cells   ·   no new parent",
                "5 shared values along this line",
            ][i],
        )
    p = Plate(
        "refine",
        "One geometry, three choices of analysis grid",
        ["h0   ·   1 cell", "h1   ·   4 cells", "h2   ·   16 cells"],
    )
    for i, x in enumerate(p.centers):
        n = 2**i
        p.box(x - 88, 109, 176, 176, MINT)
        p.grid(lambda u, v: (x - 88 + 176 * u, 285 - 176 * v), n)
        for a in range(2 * n + 1):
            for b in range(2 * n + 1):
                p.dot(x - 88 + 88 * a / n, 285 - 88 * b / n, 3.4, GOLD)
        p.text(x, 324, f"{(2 * n + 1) ** 2} Q2 nodes in section")
    p = Plate(
        "crossing",
        "Equal-radius cylinders   /   common transverse coordinate",
        ["Section at fixed y", "Moving intersection", "Separating planes"],
    )
    section_y = sqrt(92**2 - 57**2)
    for i, x in enumerate(p.centers):
        if i == 0:
            p.box(x - 96, 142, 192, 114, MINT, GREEN)
            p.box(x - 57, 103, 114, 192, PALE, GOLD)
            p.box(x - 57, 142, 114, 114, "#84beac", INK)
            for a in [-1, 1]:
                for b in [-1, 1]:
                    p.dot(x + 57 * a, 199 + 57 * b, 5, INK)
        elif i == 1:
            p.line([(x - 102, 199), (x + 102, 199)], LIGHT)
            for a in [-1, 1]:
                p.curve(
                    lambda t: (x + 92 * cos(t * pi), 199 + a * 92 * sin(t * pi)),
                    GREEN if a > 0 else GOLD,
                    3,
                )
            p.line(
                [(x + section_y, 199 - 57), (x + section_y, 199 + 57)],
                INK,
                1.5,
                dash=True,
            )
            for a in [-1, 1]:
                p.dot(x + section_y, 199 + a * 57, 4, INK)
        else:
            p.line([(x, 103), (x, 295)], LIGHT)
            p.line([(x - 96, 199), (x + 96, 199)], LIGHT)
            for a in [-1, 1]:
                p.line(
                    [(x - 95, 199 + a * 95), (x + 95, 199 - a * 95)],
                    GREEN if a > 0 else GOLD,
                    3,
                )
                for b in [-1, 1]:
                    p.dot(x + 57 * b, 199 - a * 57 * b, 5, INK)
        p.text(
            x,
            327,
            [
                "x–z   ·   common void in green",
                "y–x   ·   x = ±√(R² − y²)",
                "x–z   ·   z = x or z = −x",
            ][i],
        )


def atlas_and_field():
    p = Plate(
        'field-and-atlas',
        'One material domain, two independent partitions',
        ['Fitted charts  ·  integrate material', 'Physical leaves  ·  approximate displacement'],
        h=372,
    )
    for i, x in enumerate(p.centers):
        # Slot opens from the right. The background keeps extending over it.
        edge = [(x-184, 110), (x+184, 110), (x+184, 176), (x+22, 176)]
        for k in range(1, 41):
            a = k*pi/40
            edge.append((x+22-34*sin(a), 210-34*cos(a)))
        edge += [(x+184, 244), (x+184, 310), (x-184, 310), edge[0]]
        p.line(edge, INK, 2, MINT)
        if i:
            for col in range(10):
                for row in range(6):
                    left, top = x-200+40*col, 90+40*row
                    size = 10 if col in (4,5) and row in (2,3) else 40
                    for a in range(0,40,size):
                        for b in range(0,40,size):
                            p.box(left+a, top+b, size, size, 'none', GREEN, 0.9)
            p.line(edge, INK, 2)
        else:
            p.line([(x-65,110),(x-65,310)], GREEN, 2)
            for s in (-1,1):
                p.line([(x+22,210+34*s),(x+22,210+100*s)], GREEN, 2)
                p.line([(x-65,210+64*s),(x-2,210+24*s)],GREEN,2)
            p.line([(x-65,210),(x-12,210)], GREEN, 2)
        p.line([(x-121,110),(x-121,310)], GOLD, 3, dash=bool(i))
        p.dot(x-121,191,5,GOLD)
        p.text(x,353, ['Orange: a chart interface', 'The same interface crosses the grid'][i])


def main():
    atlas_and_field()
    from physical_space import draw as draw_physical
    draw_physical(Plate, INK, GREEN, GOLD, MINT, PALE, LIGHT)
    from joins import draw as draw_joins
    draw_joins(Plate, INK, GREEN, GOLD, MINT, PALE, LIGHT)
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for draw in (
        scale_and_shape,
        maps,
        classes,
        integration,
        fields,
        diagnostics,
        construction,
        examples,
    ):
        draw()
    for key, plate in series.items():
        path = OUT / (key + ".svg")
        if args.check:
            if not path.exists() or path.read_text() != plate.save():
                raise SystemExit(f"Regenerate {path}")
        else:
            path.write_text(plate.save())
    print(f"{len(series)} analytical plates")


if __name__ == "__main__":
    main()
