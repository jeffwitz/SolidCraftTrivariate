"""Seeded test builder: extrude the outer faces of an isolated generated star."""

from itertools import product
from random import Random
from math import lcm

from chart import QQ, x, y, z
from mixed_bernstein import box_coefficients
from star import Star
from star_geometry import original
from test_star import generated


def serialize(t, key, net, rng):
    *P, W = net
    polys = [p * t.triad[k][k] for k, p in enumerate(P)] + [W]
    degree = [max(s) for s in zip(*(p.degrees() for p in polys))]
    pts = list(zip(*(box_coefficients(p, degree) for p in polys)))
    weight = rng.randint(1, 11) * lcm(*(v.denominator for p in pts for v in p))
    return dict(
        id=key,
        degrees=degree,
        shape=[d + 1 for d in degree],
        knots=[[[0, 1]] * (d + 1) + [[1, 1]] * (d + 1) for d in degree],
        controls=[[int(v * weight) for v in p] for p in pts],
    )


def shapes(maps, rng):
    out = {}
    ends = []
    h = maps["rim", 0, 0][1].diff(y)
    width = QQ(rng.randrange(1, 5), 2)
    for s in range(2):
        step = QQ(rng.randrange(2, 7), 4)
        for k, net in maps.items():
            if k[1] != s:
                continue
            X, Y, Z, W = (p.compose(x, s) for p in net)
            out[k] = (X + (x + s - 1) * step * W, Y, Z, W)
            ends.append((k, 0, s))
            if k[0] == "foot":
                ends.append((k, 2, 0))
            if k[0] == "core" and s:
                ends.append((k, 1, 0))
            if k[0] == "foot" and s:
                ends.append((k, 2, 1))
            if k[0] == "rim" and not k[2]:
                ends.append((k, 2, 0))
        X, _, Z, W = maps["foot", s, 0]
        key = ("under", s, 0)
        out[key] = (X, 1 + h * (1 - z), Z, W)
        ends.extend([(key, 0, s), (key, 1, 0)])
    for r, layer in [("foot", 0), ("core", 0), ("core", 1)]:
        k = ("front", r, layer)
        X, _, Z, W = maps[r, 1, layer]
        out[k] = (X, -width * z if r == "foot" else width * (y - 1), Z, W)
        ends.extend([(k, 0, 0), (k, 0, 1), (k, 2, 1) if r == "foot" else (k, 1, 0)])
    return out, ends


def links():
    for s in (0, 1):
        f = ("foot", s, 0)
        c = ("core", s, 0)
        r = ("rim", s, 0)
        u = ("under", s, 0)
        for k in (f, c, r, ("core", s, 1), ("rim", s, 1)):
            yield (("inner", k), 0, s), (k, 0, 1 - s), False
        yield (("inner", f), 2, 0), (u, 2, 1), False
        yield (("inner", r), 2, 0), (u, 1, 1), True
        yield (f, 1, 1), (c, 2, 0), True
        for k in (c, r):
            yield (k, 2, 1), ((k[0], s, 1), 2, 0), False
        for layer in (0, 1):
            yield (("core", s, layer), 1, 1), (("rim", s, layer), 1, 0), False
    yield (("under", 0, 0), 0, 1), (("under", 1, 0), 0, 0), False
    for r, layer in [("foot", 0), ("core", 0), ("core", 1)]:
        d, h = (2, 1) if r == "foot" else (1, 0)
        yield (("inner", (r, 1, layer)), d, h), (("front", r, layer), d, 1 - h), False
    yield (("front", "foot", 0), 1, 1), (("front", "core", 0), 2, 0), True
    yield (("front", "core", 0), 2, 1), (("front", "core", 1), 2, 0), False


def generate(seed):
    rng = Random(seed)
    b, c = generated(seed)
    m = Star(b, c, 8)
    out, ends = shapes(original(b, c, m.ids, m.turn), rng)
    ids = {("inner", k): v for k, v in m.ids.items()}
    faces = set()
    for key, net in out.items():
        i = len(c)
        ids[key] = i
        b["parents"].append(serialize(m.turn, i, net, rng))
        c.append(
            dict(
                native_parent_id=i,
                domain=[[0, 1]] * 3,
                rails=[[[1, True], [2, True]]] if key[0] == "rim" and key[2] else [],
            )
        )
        faces.update(product([key], range(3), range(2)))

    def face(k, d, h):
        cell = c[ids[k]]
        domain = [
            [[int(2 * v), 2] for v in interval]
            for j, interval in enumerate(cell["domain"])
            if j != d
        ]
        return dict(
            parent=cell["native_parent_id"], axis=d, upper=bool(h), domain=domain
        )

    old = set()
    for p, q, rev in links():
        for f in (p, q):
            if f in faces:
                faces.remove(f)
            else:
                old.add((face(*f)["parent"], *f[1:]))
        if rng.randrange(2):
            p, q = q, p
        b["interfaces"].append(
            dict(
                first=face(*p),
                second=face(*q),
                orientation=dict(swap=False, flip_first=False, flip_second=rev),
            )
        )
    b["boundary_regions"] = [
        row
        for row in b["boundary_regions"]
        if tuple(row["region"][k] for k in ("parent", "axis", "upper")) not in old
    ] + [dict(region=face(*f)) for f in sorted(faces)]
    rng.shuffle(b["interfaces"])
    return b, c, [(ids[k], d, h) for k, d, h in ends]
