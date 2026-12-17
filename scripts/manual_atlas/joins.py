"""Planar restrictions of the selective Q2 interface test."""


def draw(plate, ink, green, orange, mint, pale, light):
    p = plate(
        "edge-jets",
        "One shared edge, three different transverse maps",
        ["Constant scale", "Sheared chart", "Variable scale"],
        382,
    )
    for i, center in enumerate(p.centers):
        x = center - 32

        def point(u, v):
            width = (2, 2, 1 + v)[i] if u >= 0 else 1
            return x + 80 * width * u, 285 - 156 * v - (39 * max(0, u) if i == 1 else 0)

        for sign, color in [(-1, mint), (1, mint if not i else pale)]:
            p.line(
                [point(u, v) for u, v in [(0, 0), (sign, 0), (sign, 1), (0, 1)]],
                ink,
                2,
                color,
            )
            for t in (0.25, 0.5, 0.75):
                p.line([point(sign * t, 0), point(sign * t, 1)], green, 1)
                p.line([point(0, t), point(sign, t)], green, 1)
        p.line([point(0, 0), point(0, 1)], ink, 4)
        for v in (0.25, 0.5, 0.75):
            start = point(0, v)
            for u in (-0.5, 0.5):
                end = point(u, v)
                dx, dy = (
                    (end[0] - x) / abs(end[0] - x),
                    (end[1] - start[1]) / abs(end[0] - x),
                )
                p.line([start, end], orange, 3)
                p.line(
                    [
                        (end[0] - 8 * dx + s * dy, end[1] - 8 * dy - s * dx)
                        for s in (-4, 4)
                    ]
                    + [end],
                    orange,
                    1,
                    orange,
                )
            p.dot(*start, 4, ink)
        p.text(
            center,
            321,
            ["Opposite   ·   ratio 2", "Directions differ", "Ratio 1 → 2"][i],
        )
        p.text(
            center,
            353,
            "Couple gradients" if not i else "Keep the shared value",
            17,
            green if not i else ink,
            weight=700,
        )

    p = plate(
        "edge-slope",
        "A cut across the join   /   one displacement component",
        [
            "C⁰    ·    one value, two slopes",
            "C¹    ·    one value, one physical slope",
        ],
        372,
    )
    for i, center in enumerate(p.centers):
        x = center - 65
        p.line([(x, 110), (x, 298)], light, 2, dash=True)
        for sign, slope, color in [(-1, 1, ink), (1, 1 if i else 0.15, green)]:
            end = -1 if sign < 0 else 2

            def pos(t, tangent=False):
                return x + 130 * t, 246 - 45 * (
                    slope * t + (0 if tangent else 0.2 * t * t)
                )

            p.curve(lambda t: pos(t * end), color, 4)
            p.line([pos(0), pos(end, True)], orange, 2, dash=True)
            p.text(x + end * 65, 318, "Width 1" if sign < 0 else "Width 2")
        p.dot(x, 246, 5)
        p.text(x, 110, "x = 0", 15)
        p.text(
            center,
            354,
            "Slopes   1  /  0.15" if not i else "Slopes   1  /  1",
            17,
            ink,
            weight=700,
        )

    p = plate(
        "edge-dofs",
        "Two Q2 cells   /   count one scalar component before supports",
        ["Independent", "Share the trace", "Tie the first differences"],
        355,
    )
    for i, center in enumerate(p.centers):
        for sign in (-1, 1):
            x = center + sign * (13 if not i else 0)
            for j in range(3):
                y = 123 + 72 * j
                p.line([(x, y), (x + sign * 108, y)], light, 2)
                p.line([(x + sign * 54 * j, 123), (x + sign * 54 * j, 267)], light, 2)
        for j in range(3):
            y = 123 + 72 * j
            if i == 2:
                p.line([(center - 54, y), (center + 54, y)], orange, 4)
            for sign in (-1, 1):
                for k in range(3):
                    if i and not k and sign < 0:
                        continue
                    x = center + sign * (54 * k + (13 if not i else 0))
                    p.dot(x, y, 8, orange if i and k == 0 else ink)
                    if i == 2 and k == 1 and sign > 0:
                        p.dot(x, y, 5, pale)
        p.text(
            center,
            304,
            ["Two sets of nine", "Three shared values", "Three dependent values"][i],
        )
        p.text(
            center,
            334,
            ["18 coefficients", "15 independent", "12 independent"][i],
            18,
            green,
            weight=700,
        )

    chain(plate, ink, green, orange, mint, pale, light)


def chain(plate, ink, green, orange, mint, pale, light):
    p = plate("edge-chain", "Three cells   /   two independent decisions", [], 358)
    p.text(180, 90, "A   ·   width 1", 17, ink, weight=700)
    p.text(420, 90, "B   ·   width 2", 17, ink, weight=700)
    p.text(740, 78, "C   ·   shear", 17, ink, weight=700)
    for x, width, rise in [(100, 160, 0), (260, 320, 0), (580, 320, 40)]:

        def point(u, v):
            return x + u * width, 276 - v * 160 - u * rise

        p.line(
            [point(0, 0), point(1, 0), point(1, 1), point(0, 1)],
            ink,
            2,
            pale if rise else mint,
        )
        p.line([point(0, 0.5), point(1, 0.5)], light, 2)
        p.line([point(0.5, 0), point(0.5, 1)], light, 2)
        for u in (0, 0.5, 1):
            for v in (0, 0.5, 1):
                p.dot(*point(u, v), 6, ink)
    for y in (116, 196, 276):
        p.line([(180, y), (420, y)], green, 4)
        p.dot(260, y, 9, green)
        p.dot(260, y, 5, mint)
        p.dot(580, y, 8, orange)
    p.text(260, 313, "A – B    ·    C¹", 19, green, weight=700)
    p.text(580, 313, "B – C    ·    C⁰", 19, ink, weight=700)
    p.text(260, 340, "3 gradient equations", 16)
    p.text(580, 340, "Shared values only", 16)

    # A strip of width 1+t. Each row moves only along its own ruling.
    p = plate(
        "edge-speed",
        "Changing the speed without moving the boundary",
        ["Affine ruling", "Compatible cubic ruling"],
        374,
    )
    for cubic, center in enumerate(p.centers):
        origin = center - 56

        def point(s, t):
            extra = max(s, 0) ** (3 if cubic else 1)
            return origin + 120 * (s + t * extra), 284 - 174 * t

        for side in (-1, 1):
            p.line(
                [point(s, t) for s, t in [(0, 0), (side, 0), (side, 1), (0, 1)]],
                ink, 2, mint,
            )
            for step in (0.25, 0.5, 0.75):
                p.line([point(side * step, 0), point(side * step, 1)], green, 1)
                p.line([point(0, step), point(side, step)], green, 1)
        p.line([point(0, 0), point(0, 1)], ink, 3)
        for t in (0.25, 0.5, 0.75):
            x, y = point(0, t)
            for sign in (-1, 1):
                speed = 1 if cubic or sign < 0 else 1 + t
                end = x + sign * 36 * speed
                p.line([(x, y), (end, y)], orange, 3)
                p.line([(end - sign * 7, y + j) for j in (-4, 4)] + [(end, y)], orange, 1, orange)
            p.dot(x, y, 4, ink)
        p.text(center, 317, ["x = (1 + t)s", "x = s + t s³"][cubic], 18, ink, weight=700)
        p.text(center, 347, ["Right speed varies from 1 to 2", "Unit speed on both sides"][cubic])
