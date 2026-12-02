"""Conceptual diagrams for native geometry, interfaces and proof contracts."""
import math
from .svg import cube


def philosophy(svg, p):
    for x, label in zip([40, 405, 770], svg.labels["panels"]):
        svg.panel(x, 120, 310, 420, label)
    svg.rect(80, 207, 220, 180, "teal_pale", "teal", width=2.2)
    svg.circle(188, 295, p["hole_radius"], "white", "teal")
    svg.line(80, 207, 300, 207, "orange", 4)
    svg.text(81, 185, "Named sketch boundary", 18, "orange")
    svg.lines(62, 439, ["Contours + feature parameters", "Source faces + material intent"], 18)
    cube(svg, 446, 232, 150, divisions=p["parent_divisions"])
    svg.pill(465, 425, "Parent P", width=142)
    svg.text(425, 484, "Knots refine the representation.", 18)
    svg.text(425, 511, "The parent keeps its identity.", 18)
    svg.path("M 812 385 L 812 218 L 967 218 A 47 47 0 0 1 1014 265 L 1014 385 Z", "blue_pale", "blue", 2.2)
    svg.path("M 967 218 A 47 47 0 0 1 1014 265", "none", "orange", 4)
    svg.circle(967, 218, 4)
    svg.circle(1014, 265, 4)
    svg.lines(790, 442, ["Same prepared parent IDs", "Exact interfaces + target proof", "Recorded edit and replay"], 18)
    svg.arrow(360, 310, 395, 310)
    svg.arrow(725, 310, 760, 310)
    svg.line(70, 579, 1050, 579, "border", 1)
    svg.text(70, 611, "Derived views", 19, "slate", weight=700)
    svg.text(275, 611, "Bézier extraction", 18)
    svg.text(529, 611, "STEP boundary", 18)
    svg.text(788, 611, "Analysis space: separate gate", 18)


def persistent_parent(svg, p):
    for x, label in zip([40, 405, 770], svg.labels["panels"]):
        svg.panel(x, 120, 310, 430, label)
    cube(svg, 90, 225, 146)
    cube(svg, 455, 225, 146, divisions=p["knots"])
    svg.text(195, 427, f'Parent {p["parent_id"]}', 22, "blue", "middle", 700)
    svg.text(560, 427, f'Parent {p["parent_id"]}', 22, "blue", "middle", 700)
    svg.text(195, 465, "1 parent · 1 span", 19, anchor="middle")
    svg.text(560, 465, f'1 parent · {len(p["knots"]) + 1} spans', 19, anchor="middle")
    count = len(p["knots"]) + 1
    strip_width = min(43, 220 / count)
    for i in range(count):
        x = 807 + i * (strip_width + 13)
        svg.polygon([(x, 235), (x + 15, 223), (x + strip_width + 15, 223), (x + strip_width, 235)], "purple_pale", "purple")
        svg.rect(x, 235, strip_width, 138, "blue_pale", "purple")
        svg.text(x + strip_width / 2, 402, str(i + 1), 18, "purple", "middle")
    svg.text(925, 452, "Derived cell views", 20, "purple", "middle", 700)
    svg.lines(925, 485, ["Exploded for readability", "No new persistent parents"], 18, anchor="middle")
    svg.arrow(360, 303, 395, 303)
    svg.arrow(725, 303, 760, 303)
    svg.text(560, 606, "Same physical map · same material · more parameter intervals", 22, "blue", "middle")


def face_grid(svg, x, y, w, h, knots, color="purple"):
    svg.rect(x, y, w, h, "blue_pale", "blue", width=2)
    for knot in knots:
        svg.line(x + w * knot, y, x + w * knot, y + h, color, 2)


def exact_interface(svg, p):
    left, right = p["left_knots"], p["right_knots"]
    common = sorted(set(left + [1 - x for x in right]))
    svg.panel(40, 120, 495, 262, svg.labels["panels"][0])
    svg.panel(585, 120, 495, 262, svg.labels["panels"][1])
    face_grid(svg, 85, 188, 390, 125, left)
    face_grid(svg, 630, 188, 390, 125, [1 - knot for knot in right])
    svg.arrow(85, 339, 470, 339, "blue")
    svg.text(280, 364, "u increases →", 18, "blue", "middle")
    svg.arrow(1020, 339, 635, 339, "teal")
    svg.text(825, 364, "← stored parameter increases", 18, "teal", "middle")
    svg.arrow(280, 396, 456, 439, "purple")
    svg.arrow(825, 396, 664, 439, "purple")
    svg.text(560, 429, "Temporary common refinement", 21, "purple", "middle", 700)
    face_grid(svg, 360, 452, 400, 98, common)
    svg.lines(72, 462, ["Stored A", "unchanged"], 19, "blue")
    svg.lines(928, 462, ["Stored B", "unchanged"], 19, "teal", anchor="middle")
    svg.text(560, 585, "F_A(u, v) = F_B(1 − u, v)", 25, "ink", "middle")
    svg.text(560, 618, "Prove rational trace identities under the recorded correspondence.", 18, "muted", "middle")


def proof_contract(svg, p):
    svg.panel(40, 120, 500, 300, svg.labels["panels"][0])
    svg.rect(86, 207, 210, 115, "blue_pale", "blue", width=2)
    svg.rect(248, 230, 210, 115, "teal_pale", "teal", width=2)
    svg.rect(248, 230, 48, 92, "red_pale", "red", width=2)
    svg.text(131, 247, "A", 26, "blue", weight=700)
    svg.text(370, 280, "B", 26, "teal", weight=700)
    svg.lines(70, 375, ["det DF_A > 0 and det DF_B > 0", "do not prove a material partition."], 18)
    svg.panel(580, 120, 500, 300, svg.labels["panels"][1])
    x0, width, baseline, scale = 625, 410, 307, 74
    svg.line(x0, baseline, x0 + width, baseline, "border", 1.5)
    value = lambda t: 1 - 1.6 * math.exp(-((t - p["dip_center"]) / p["dip_width"]) ** 2)
    points = [(x0 + t / 180 * width, baseline - value(t / 180) * scale) for t in range(181)]
    svg.polyline(points, "red", 2.6)
    for t in p["sample_positions"]:
        svg.circle(x0 + t * width, baseline - value(t) * scale, 4.5, "teal")
    svg.text(x0 - 8, baseline + 5, "0", 18, "muted", "end")
    svg.lines(607, 375, ["A certificate covers a stated domain.", "A sample only checks its own point."], 18)
    obligations = [
        ("Exact interfaces", ["Oriented trace", "identities"]),
        ("Valid maps", ["Orientation", "+ injectivity"]),
        ("Correct material", ["Coverage", "+ no overlap"]),
        ("Requested target", ["Exact or bounded", "fidelity"]),
    ]
    for i, (title, detail) in enumerate(obligations):
        x = 40 + i * 265
        svg.panel(x, 445, 245, 100)
        svg.text(x + 16, 480, title, 20, "blue", weight=700)
        svg.lines(x + 16, 506, detail, 18, "muted", leading=22)
    svg.rect(40, 565, 505, 62, "green_pale", "none", 10)
    svg.text(60, 602, "Proved → accept the complete candidate", 20, "green")
    svg.rect(570, 565, 510, 62, "red_pale", "none", 10)
    svg.text(590, 602, "Unproved → refuse; keep the prior body", 19, "red")


def three_statuses(svg, p):
    svg.panel(40, 120, 410, 360, svg.labels["panels"][0])
    svg.panel(660, 120, 420, 360, svg.labels["panels"][1])
    x, y, size = 100, 410, 210
    svg.rect(x, y - size, size, size, "blue_pale", "blue")
    for value in p["grid"]:
        svg.line(x + value * size, y, x + value * size, y - size, "purple", 1)
        svg.line(x, y - value * size, x + size, y - value * size, "purple", 1)
    svg.line(x, y, x, y - size, "orange", 4)
    svg.text(x - 15, y - size / 2, "u = 0", 18, "orange", "end")
    svg.text(x + size / 2, 448, "(u, v) ∈ [0, 1]²", 19, anchor="middle")
    x, y, size = 735, 410, 250
    svg.polygon([(x, y), (x + size, y), (x + size, y - size)], "teal_pale", "teal", 2.2)
    for value in p["grid"]:
        svg.line(x + value * size, y, x + value * size, y - value * size, "purple", 1)
        svg.line(x, y, x + size, y - value * size, "purple", 1)
    svg.circle(x, y, 6, "orange")
    svg.text(861, 448, "u = x,  v = y / x  when x > 0", 18, anchor="middle")
    svg.arrow(473, 288, 633, 288, "purple")
    svg.text(553, 247, "G(u,v) = (u, uv)", 20, "purple", "middle")
    svg.text(553, 329, "det DG = u", 20, "purple", "middle")
    svg.text(553, 364, "Only the boundary", 18, "muted", "middle")
    svg.text(553, 388, "u = 0 collapses.", 18, "muted", "middle")
    cards = [
        (40, "Geometry", "Valid triangle", "Interior is one-to-one", "green"),
        (395, "Map regularity", "Boundary singularity", "Record the collapsed set", "orange"),
        (750, "Analysis", "Separate qualification", "Space + integrals + solver", "purple"),
    ]
    for x, title, status, detail, color in cards:
        svg.rect(x, 505, 330, 116, f"{color}_pale", "none", 10)
        svg.text(x + 18, 535, title, 19, color, weight=700)
        svg.text(x + 18, 571, status, 21, color)
        svg.text(x + 18, 602, detail, 18)
