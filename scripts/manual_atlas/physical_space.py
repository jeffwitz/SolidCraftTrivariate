"""Cross sections and scalar examples for the CAD to IGA reading path."""


def draw(Plate, ink, green, orange, mint, peach, pale):
    p = Plate(
        "gradient-loss",
        "The same physical slope needs different parameter derivatives",
        ["Two affine charts", "Equal local slopes", "Equal physical slopes"],
    )
    for i, x in enumerate(p.centers):
        a = x - 117
        seam, b = a + 78, a + 234
        for left, right, color in [(a, seam, mint), (seam, b, peach)]:
            p.box(left, 120, right - left, 146, color)
            for j in range(5):
                u = left + (right - left) * j / 4
                p.line([(u, 120), (u, 266)], ink if j in (0, 4) else pale, 1.2)
        p.line([(a, 266), (b, 266)], ink, 1.5)
        if i:
            y = 202 if i == 1 else 258 - 112 / 3
            p.line([(a, 258), (seam, y), (b, 146)], green, 4)
            p.dot(seam, y)
            p.text(a + 39, 151, "1", 19, ink)
            p.text(seam + 78, 246, "½" if i == 1 else "1", 19, ink)
        else:
            p.text(a + 39, 198, "h", 18, ink, weight=700)
            p.text(seam + 78, 198, "2h", 18, ink, weight=700)
        p.text(x, 293, "x →", 16, ink)
        p.text(
            x,
            326,
            [
                "One unit interval per chart",
                "Kink in displacement",
                "Right derivative doubled",
            ][i],
        )

    p = Plate(
        "grid-basis",
        "What crosses the seam is a function, not a control mesh",
        ["One quadratic spline", "Its first derivative", "Extension near a cut"],
    )
    for i, x in enumerate(p.centers[:2]):
        y = 196 if i else 276
        for j in range(4):
            u = x - 120 + 80 * j
            p.line([(u, 110), (u, 283)], pale, 1)
            p.text(u, 305, str(j))
        p.line([(x - 125, y), (x + 125, y)], ink, 1.5)
        for k in range(3):

            def curve(t):
                v = [t * t / 2, 0.5 + t - t * t, (1 - t) ** 2 / 2][k]
                d = [t, 1 - 2 * t, t - 1][k]
                return x - 120 + (k + t) * 80, y - (78 * d if i else 200 * v)

            p.curve(curve, green, 3)
            if k:
                p.dot(*curve(0))
        p.text(x, 333, ["Values agree at 1 and 2", "No jump at either knot"][i])
    x = p.centers[-1]
    p.box(x - 122, 128, 202, 135, mint)
    p.line([(x + 80, 114), (x + 80, 280)], ink, 2.5)
    p.text(x - 39, 156, "Material", 17, ink)
    for j in range(4):
        u = x - 100 + 66 * j
        p.dot(u, 203, 7, green if j < 3 else orange)
        p.text(u, 240, str(j), 16, ink)
    p.text(x, 302, "c₃ = c₀ − 3c₁ + 3c₂", 18, ink)
    p.text(x, 333, "Quadratic sequence in index")

    p = Plate(
        "physical-moments",
        "One quadrature point, two coordinate systems",
        ["Native Gauss nodes", "Mapped into material", "One grid cell"],
    )
    # Two-point Gauss in each half interval. X=(s,t(0.4+0.6s)).
    g = [
        0.25 * (1 + sign / 3**0.5) + panel / 2 for panel in range(2) for sign in (-1, 1)
    ]
    for i, x in enumerate(p.centers):
        a = x - 103

        def pos(u, v):
            return a + 206 * u, 281 - v * 174

        if i == 2:
            p.box(a, 107, 206, 174, mint, ink)
            for s in g:
                for t in g:
                    y = t * (0.4 + 0.6 * s)
                    if 0.5 < s < 1 and 0 < y < 0.5:
                        p.dot(*pos(2 * s - 1, 2 * y), 6, orange)
        else:

            def at(u, v):
                return pos(u, v if not i else v * (0.4 + 0.6 * u))

            p.line([at(0, 0), at(1, 0), at(1, 1), at(0, 1)], ink, 2, mint)
            p.line([at(0, 0.5), at(1, 0.5)], green, 1.5, dash=bool(i))
            p.line([at(0.5, 0), at(0.5, 1)], green, 1.5)
            if i:
                p.line([pos(0, 0.5), pos(1, 0.5)], ink, 2)
                p.box(x, 194, 103, 87, "none", orange, 2)
            for s in g:
                for t in g:
                    picked = s > 0.5 and t * (0.4 + 0.6 * s) < 0.5
                    p.dot(*at(s, t), 4.8, orange if picked else ink)
        p.text(
            x,
            325,
            [
                "Four integration panels",
                "Bin by physical position",
                "Accumulate weighted powers",
            ][i],
        )
