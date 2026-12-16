"""Analytic sections for the fitted and immersed field contract."""


def draw(plate, ink, green, gold, mint, pale, light):
    # The horizontal coordinate is physical distance z = 63/8 + t/8.
    p = plate(
        "affine-weight",
        "One straight line inside a rational fillet",
        ["Axial position", "Displacement error", "Strain error"],
        h=356,
    )
    for i, x in enumerate(p.centers):
        a = x - 112
        z = [277, 204, 207][i]
        p.line([(a, 108), (a, 288)], light)
        p.line([(a, z), (a + 224, z)], ink, 1.4)
        for t, label in [(0, "0"), (0.5, "½"), (1, "1")]:
            p.line([(a + 224 * t, 110), (a + 224 * t, 288)], light, 1, dash=True)
            p.text(a + 224 * t, 307, label, 15)
        p.text(
            x,
            338,
            ["z − z(0)  ·  mm", "Q2/W minus target  ·  µm", "Per unit axial strain"][i],
        )

    def cubic(t):
        return t * (t - 0.5) * (t - 1)

    def strain(t):
        return (2 * t * cubic(t) - (3 * t * t - 3 * t + 0.5) * (1 + t * t)) / (
            1 + t * t
        ) ** 2

    def error(t):
        return -125 * cubic(t) / (1 + t * t)

    for i, y in enumerate(
        [
            lambda t: 277 - 148 * t,
            lambda t: 204 - 13 * error(t),
            lambda t: 207 - 152 * strain(t),
        ]
    ):
        a = p.centers[i] - 112
        p.curve(lambda t: (a + 224 * t, y(t)), green if i == 0 else gold, 3, 100)
        for t in (0, 0.5, 1):
            p.dot(a + 224 * t, y(t), 4, ink)
    p.text(171, 130, "+0.125", 15, green)
    p.text(415, 253, "−5.51", 15, gold)
    p.dot(424, 204 - 13 * error(0.25), 4, gold)
    p.text(867, 122, "+0.20 at ½", 15, gold)
    p.text(728, 260, "−0.50", 15, gold)

    # Inward from x=0 on each side. Equal trace u=x*y², derivative on B
    # requires (1+s)*s². Its nodal Q2 interpolant differs by -cubic(s).
    p = plate(
        "variable-speed-join",
        "Why three matching slopes can miss a jump",
        ["Two parameter grids", "Inward slope on B", "Between the samples"],
        h=366,
    )
    p.grid(lambda r, s: (121 - 74 * r, 280 - 168 * s), 4)
    p.grid(lambda r, s: (121 + 74 * r * (1 + s), 280 - 168 * s), 4)
    p.line([(121, 112), (121, 280)], gold, 4)
    for k in range(3):
        p.dot(121, 280 - k * 84, 4, ink)
    p.text(84, 190, "A", 18, ink, weight=700)
    p.text(172, 190, "B", 18, ink, weight=700)
    p.text(160, 313, "Speed ratio 1 + s")
    p.text(160, 342, "s increases upwards")
    for x, zero in [(480, 272), (800, 197)]:
        p.line([(x - 112, 112), (x - 112, 281)], light)
        p.line([(x - 112, zero), (x + 112, zero)], ink, 1.3)
        for t, label in [(0, "0"), (0.5, "½"), (1, "1")]:
            p.line(
                [(x - 112 + 224 * t, 112), (x - 112 + 224 * t, 281)],
                light,
                1,
                dash=True,
            )
            p.text(x - 112 + 224 * t, 305, label, 15)
    p.curve(lambda s: (368 + 224 * s, 272 - 76 * (1 + s) * s * s), green, 3, 90)
    p.curve(lambda s: (368 + 224 * s, 272 - 76 * (2.5 * s * s - 0.5 * s)), gold, 2, 90)
    p.curve(lambda s: (688 + 224 * s, 197 + 1500 * cubic(s)), gold, 3, 90)
    for s in (0, 0.5, 1):
        p.dot(368 + 224 * s, 272 - 76 * (1 + s) * s * s, 4, ink)
        p.dot(688 + 224 * s, 197, 4, ink)
    p.text(416, 137, "Required", 16, green)
    p.text(416, 162, "Fitted Q2", 16, gold)
    p.text(480, 342, "Same three values")
    p.text(800, 342, "Fitted minus required")
    p.text(739, 155, "negative", 15, gold)
    p.text(867, 241, "positive", 15, gold)
