"""Geometric diagrams generated from explicit educational parameters."""
import math
from .svg import circle_arc, transform


def folded_section(svg, origin, p, treated):
    w, h = p["width"], p["height"]
    cx, cy = w / 2, h / 2
    hx, hy = p["core_half_width"], p["core_half_height"]
    scale = min(400 / w, 300 / h)
    at = transform(origin[0], origin[1], scale, True)
    top, right, bottom, left = (cx, cy + hy), (cx + hx, cy), (cx, cy - hy), (cx - hx, cy)
    core = [top, right, bottom, left]
    corners = [
        [(cx, h), (w, h), (w, cy), right, top],
        [(0, cy), (0, h), (cx, h), top, left],
        [(cx, 0), (0, 0), (0, cy), left, bottom],
        [(w, cy), (w, 0), (cx, 0), bottom, right],
    ]
    colors = ["blue_pale", "teal_pale", "blue_pale", "teal_pale"]
    if treated:
        r = p["fillet_radius"]
        arc = circle_arc((w - r, h - r), r, math.pi / 2, 0)
        corners[0] = [(cx, h)] + arc + [(w, cy), right, top]
    for points, color in zip(corners, colors):
        svg.polygon([at(point) for point in points], color, "slate", 1.6)
    svg.polygon([at(point) for point in core], "slate_pale", "slate", 1.8)
    for vertex, edge in [((w, h), (top, right)), ((0, h), (left, top)), ((0, 0), (bottom, left)), ((w, 0), (right, bottom))]:
        middle = tuple((edge[0][i] + edge[1][i]) / 2 for i in [0, 1])
        end = vertex
        if treated and vertex == (w, h):
            r = p["fillet_radius"]
            end = (w - r + r / math.sqrt(2), h - r + r / math.sqrt(2))
        svg.polyline([at(middle), at(end)], "purple", 2, "7 6")
    for pos, name in [((cx, cy), "P0"), ((w * 0.80, h * 0.78), "P1"), ((w * 0.20, h * 0.78), "P2"), ((w * 0.20, h * 0.22), "P3"), ((w * 0.80, h * 0.22), "P4")]:
        x, y = at(pos)
        svg.text(x, y + 6, name, 20, "blue", "middle", 700)
    if treated:
        svg.polyline([at(point) for point in arc], "orange", 4)
        for point in [arc[0], arc[-1]]:
            svg.circle(*at(point), 4.5)
    else:
        svg.circle(*at((w, h)), 5.5, "orange")


def embedded_edge(svg, p):
    svg.panel(40, 120, 500, 450, svg.labels["panels"][0])
    svg.panel(580, 120, 500, 450, svg.labels["panels"][1])
    folded_section(svg, (85, 485), p, False)
    folded_section(svg, (625, 485), p, True)
    svg.lines(65, 528, ["Crease = internal knot on one parent side"], 18, "purple")
    svg.lines(605, 528, ["Core and parent interfaces stay fixed"], 18, "blue")
    svg.line(68, 608, 112, 608, "purple", 2, "7 6")
    svg.text(124, 615, "Parameter line", 18, "purple")
    svg.line(364, 608, 408, 608, "orange", 4)
    svg.text(420, 615, "Changed outer profile", 18, "orange")
    svg.text(840, 615, "5 parents → 5 parents", 20, "blue", "middle", 700)


def pocket_section(svg, origin, p, treated):
    a, b, c, r = p["a"], p["b"], p["c"], p["radius"]
    scale = 300 / (a + b)
    at = transform(origin[0], origin[1], scale, True)
    rail = [(a, 0), (0, 0), (0, a)]
    if treated:
        rail = [(a, 0)] + circle_arc((r, r), r, -math.pi / 2, -math.pi) + [(0, a)]
    w_boundary = [(-b, -b), (a, -b)] + rail + [(-b, a)]
    f_boundary = rail + [(c, a), (c, c), (a, c)]
    svg.polygon([at(point) for point in w_boundary], "blue_pale", "blue", 1.6)
    svg.polygon([at(point) for point in f_boundary], "teal_pale", "teal", 1.6)
    svg.polygon([at(point) for point in [(c, c), (a, c), (a, a), (c, a)]], "slate_pale", "slate", 1.6)
    svg.polyline([at(point) for point in rail], "orange" if treated else "purple", 3)
    for pos, name, color in [((-b / 2, -b / 2), "W", "blue"), ((a * 0.66, c / 2), "F", "teal"), (((a + c) / 2, (a + c) / 2), "R", "slate")]:
        x, y = at(pos)
        svg.text(x, y + 7, name, 24, color, "middle", 700)
    if treated:
        x, y = at((r * 0.25, r * 0.25))
        svg.arrow(x + 67, y + 49, x + 7, y + 7, "orange")
        svg.lines(x + 74, y + 54, ["Shared", "arc"], 18, "orange", leading=22)
    return at


def pocket_termination(svg, p):
    svg.panel(40, 120, 355, 455, svg.labels["panels"][0])
    svg.panel(415, 120, 355, 455, svg.labels["panels"][1])
    svg.panel(790, 120, 290, 455, svg.labels["panels"][2])
    pocket_section(svg, (175, 405), p, False)
    pocket_section(svg, (550, 405), p, True)
    svg.text(217, 543, "W + F + R = the same square", 18, "ink", "middle")
    svg.text(592, 535, "Area transfers from F to W", 18, "ink", "middle")
    svg.text(592, 562, "ΔA = (1 − π/4) r²", 18, "orange", "middle")
    svg.rect(822, 215, 106, 130, "blue_pale", "blue", width=2)
    svg.text(875, 262, "W", 24, "blue", "middle", 700)
    svg.text(875, 292, "upper", 18, "blue", "middle")
    svg.lines(934, 250, ["Pocket", "void"], 18, "muted")
    svg.rect(822, 345, 225, 146, "teal_pale", "slate", width=2)
    svg.polygon([(822, 345), (928, 345), (914, 491), (822, 491)], "blue_pale", "blue", 1.6)
    svg.rect(1004, 345, 43, 146, "slate_pale", "slate", width=1.6)
    svg.line(809, 345, 1060, 345, "slate", 2, "6 4")
    svg.line(928, 215, 928, 345, "orange", 4)
    svg.circle(928, 345, 5)
    svg.text(1045, 335, "floor: z = 0", 18, "slate", "end")
    svg.text(1045, 199, f"z = {p['upper_height']:g}", 18, "muted", "end")
    svg.text(1045, 509, f"z = −{p['lower_height']:g}", 18, "muted", "end")
    svg.text(846, 427, "W", 21, "blue")
    svg.text(952, 427, "F", 21, "teal")
    svg.text(1025, 427, "R", 21, "slate", "middle")
    svg.lines(935, 536, ["Below: unchanged material", "Charts may redistribute it"], 18, anchor="middle")
    svg.text(560, 613, "The design edge stops at the floor; its parameter supports may continue below.", 20, "blue", "middle")


def rational_controls(svg, p):
    svg.panel(40, 120, 525, 490, svg.labels["panels"][0])
    svg.panel(590, 120, 490, 490, svg.labels["panels"][1])
    origin, scale = (135, 480), 265
    at = transform(*origin, scale, True)
    controls = p["homogeneous_controls"]
    euclidean = [(x / w, y / w) for x, y, w in controls]
    svg.arrow(135, 480, 461, 480, "muted", 1.5)
    svg.arrow(135, 480, 135, 177, "muted", 1.5)
    svg.text(476, 486, "x", 19, "muted")
    svg.text(121, 171, "y", 19, "muted", "end")
    svg.polyline([at(point) for point in euclidean], "purple", 2, "6 5")

    def curve(t):
        basis = [(1 - t) ** 2, 2 * t * (1 - t), t * t]
        h = [sum(b * point[axis] for b, point in zip(basis, controls)) for axis in range(3)]
        return h[0] / h[2], h[1] / h[2]

    count = p["drawing_samples"]
    svg.polyline([at(curve(i / count)) for i in range(count + 1)], "blue", 3.2)
    for point in euclidean:
        svg.circle(*at(point), 5, "purple")
    for t in p["parameter_samples"]:
        if t in [0, 1]:
            continue
        x, y = at(curve(t))
        svg.circle(x, y, 4, "teal")
        svg.text(x + 12, y - 10, f"t = {t:g}", 18, "teal")
    svg.lines(418, 225, ["P1 = (1, 1)", "w1 = 1"], 18, "purple", leading=25)
    svg.lines(414, 426, ["P0 = (1, 0)", "w0 = 1"], 18, "purple", leading=25)
    svg.lines(160, 186, ["P2 = (0, 1), w2 = 2"], 18, "purple")
    svg.text(81, 554, "Control polygon ≠ physical boundary", 21, "purple")
    svg.lines(620, 201, ["H0 = (1, 0, 1)", "H1 = (1, 1, 1)", "H2 = (0, 2, 2)"], 23, "blue", leading=42)
    svg.line(619, 320, 1045, 320, "border", 1)
    svg.lines(620, 357, ["x(t) = (1 − t²) / (1 + t²)", "y(t) = 2t / (1 + t²)", "x(t)² + y(t)² = 1"], 21, leading=36)
    svg.text(620, 464, "Denominator 1 + t² > 0", 18, "teal")
    svg.text(620, 499, "Common scale changes no point:", 18, "muted")
    svg.lines(620, 527, ["(2, 4, 2) and (6, 12, 6)", "both represent (1, 2)."], 21, leading=31)


def l_section(p):
    w, h = p["stock"]
    cw, ch = p["cut"]
    return [(0, 0), (w, 0), (w, h - ch), (w - cw, h - ch), (w - cw, h), (0, h)]


def construction_recipes(svg, p):
    for x, label in zip([40, 405, 770], svg.labels["panels"]):
        svg.panel(x, 120, 310, 420, label)
    w, h = p["stock"]
    cw, ch = p["cut"]
    scale = min(220 / w, 200 / h)
    at = transform(80, 391, scale, True)
    x0, y0 = at((0, h))
    svg.rect(x0, y0, w * scale, h * scale, "blue_pale", "blue", width=2)
    x1, y1 = at((w - cw, h))
    svg.rect(x1, y1, cw * scale, ch * scale, "orange_pale", "orange", width=2)
    svg.text(100, 363, "A", 27, "blue", weight=700)
    svg.text(x1 + cw * scale / 2, y1 + ch * scale / 2 + 8, "B", 25, "orange", "middle", 700)
    svg.lines(64, 451, ["Exact contours and identities", f"Extrusion interval I = [0, {p['height']:g}]"], 18)
    at2 = transform(445, 391, scale, True)
    outline = l_section(p)
    svg.polygon([at2(point) for point in outline], "teal_pale", "teal", 2.2)
    svg.text(556, 451, "A ∖ B", 26, "teal", "middle", 700)
    svg.text(556, 490, "Choose and certify local maps", 18, "muted", "middle")
    front = transform(802, 413, scale * 0.83, True)
    dx, dy = p["height"] * 23.2, -p["height"] * 32.8
    bottom = [front(point) for point in outline]
    top = [(x + dx, y + dy) for x, y in bottom]
    for i, j in [(0, 1), (1, 2), (2, 3)]:
        svg.polygon([bottom[i], bottom[j], top[j], top[i]], "blue_pale", "blue")
    svg.polygon(top, "teal_pale", "teal", 2)
    svg.polyline(bottom + [bottom[0]], "blue", 2)
    svg.lines(793, 461, ["History guides preparation.", "It does not prove validity."], 18)
    svg.arrow(360, 300, 395, 300)
    svg.arrow(725, 300, 760, 300)
    svg.text(560, 591, "(A × I) ∖ (B × I) = (A ∖ B) × I", 26, "blue", "middle")
    svg.text(560, 625, "This identity applies to the illustrated common-interval extrusion.", 18, "muted", "middle")
