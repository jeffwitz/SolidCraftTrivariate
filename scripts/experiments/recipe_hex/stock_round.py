"""Independent J2c readback of whole mitered stocks. Uses the J1 archive only for dimensions."""

import json
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from math import comb, pi, sqrt
from subprocess import check_output
from zipfile import ZipFile

import numpy as np
import annulus
from pocket import face_key

EXE = annulus.EXE.with_name("recipe_round")
OUT = annulus.ROOT / "docs/results/recipe-round.json"


def cases():
    walls = ["stock", "round", "north", "east", "south", "west"]
    yield "plate", (18, 14, 10, 2), walls
    base = list(annulus.known())[1][1]
    with ZipFile(annulus.ROOT / "docs/results/opening-bevel-fit/inputs.zip") as z:
        features = json.loads(z.read("feature.json"))["edits"]
    (op,) = [e for e in features if e.get("operation", {}).get("kind") == "fillet"]
    outline = base["outer"]
    assert op["cap"] == "end" and op["wall_feature"] == "outer/" + outline["id"]
    edges = outline["nurbs_entities"]
    xy = []
    for i, e in enumerate(edges):
        (x, y, w), p = e["controls"]
        q = edges[(i + 1) % len(edges)]["controls"][0]
        assert (
            e["degree"] == 1
            and p[2] > 0
            and q[2] > 0
            and all(p[k] * q[2] == q[k] * p[2] for k in (0, 1))
        )
        xy.append((Q(x, w), Q(y, w)))
    (x, y), (u, v), (s, t), (m, n) = xy
    assert x == m < s == u and y == v < n == t
    yield (
        "stock-only",
        (u - x, t - y, base["height_mm"], Q(*op["operation"]["radius_mm"])),
        [
            base["base_operation_id"],
            op["wall_feature"],
            *[edges[i]["id"] for i in [2, 1, 0, 3]],
        ],
    )
    for i in range(1, 9):
        yield f"held-{i}", (14 + 2 * i, 12 + i, 10 + i, 1 + i % 3), walls


def cylinder(face, side, dims):
    # The meridian is independent of the along-edge parameter. At each
    # of 9 distinct parameters, check a polynomial identity of degree <= 8.
    a, b, h, r = map(Q, dims)
    k = 1 - side % 2
    sign = 1 if side < 2 else -1
    assert face.shape == (5, 3, 4)
    for curve in face.transpose(1, 0, 2):
        for p, q in zip(curve, face[:, 0]):
            assert all(p[i] == q[i] for i in [k, 2, 3])
    for t in range(9):
        co = [comb(4, i) * t**i * (8 - t) ** (4 - i) for i in range(5)]
        x, y, z, w = np.array(co, dtype=object) @ face[:, 0]
        d = sign * (x, y)[k] - ((a, b)[k] / 2 - r) * w
        e = z - (h - r) * w
        assert d >= 0 and e >= 0 and d * d + e * e == (r * w) ** 2


def boundary(face, dims):
    a, b, h, r = map(Q, dims)
    x, y, z, w = face.reshape(-1, 4).T
    for p, s in [(z, 0), (z, h), (x, a / 2), (x, -a / 2), (y, b / 2), (y, -b / 2)]:
        if np.all(p == s * w):
            return True
    return False


def readback(data, dims, other):
    header, *lines = data.splitlines()
    nx, ny, nz = map(int, header.split())
    assert len(lines) == nx * ny * (nz + 2) + 2 * (nx + ny) * (2 * nz + 3) <= 12000
    a, b, h, r = map(Q, dims)
    assert [nx, ny, nz] == [
        int(-(-x // (2 * r))) for x in (a - 2 * r, b - 2 * r, h - r)
    ]
    assert len(other) == 1 + len(lines) and other[0] == header
    incidence = {}
    interior = 0
    vol = upper = observed = 0
    scaled = 1.0
    turns = Counter()
    for no, (raw, moved) in enumerate(zip(lines, other[1:])):
        s, i, j, k, d, c, *vals = raw.decode().split()
        s, i, j, k = map(int, (s, i, j, k))
        arr = np.array([Q(x) for x in vals], dtype=object).reshape(
            (5, 5, 3, 4) if s else (3, 3, 5, 4)
        )
        assert np.all(arr[..., 3] > 0) and 0 < Q(c) <= 2500
        m = moved.decode().split()
        assert (
            m[:4] == raw.decode().split()[:4]
            and Q(m[4]) == 8 * Q(d)
            and Q(m[5]) == Q(c)
        )
        n = np.array([Q(x) for x in m[6:]], dtype=object).reshape(-1, 4)
        for p, pp in zip(arr.reshape(-1, 4), n):
            x, y, z, w = p
            xx, yy, zz, ww = pp
            assert [11 * ww - yy, xx - 17 * ww, zz, ww] == [
                11 * w - 2 * y,
                2 * x - 17 * w,
                2 * z,
                w,
            ]
        upper = max(upper, sqrt(Q(c)))
        v, obs, sc = annulus.numeric(arr, {"det_lower": d, "kappa_squared_upper": c})
        vol += v
        observed = max(observed, obs)
        scaled = min(scaled, sc)
        for axis in range(3):
            for hi in (0, 1):
                f = np.take(arr, -hi, axis=axis)
                key, sg = face_key(f)
                sign = sg * (-1) ** axis * (2 * hi - 1)
                exposed = (
                    (axis == 2 and k == (nz + 1 if hi else 0))
                    if not s
                    else (
                        (
                            axis == 0
                            and hi
                            and (k < 2 * nz and k % 2 or k in (2 * nz, 2 * nz + 1))
                        )
                        or (axis == 1 and not hi and k in [0, 1])
                    )
                )
                if key in incidence:
                    old = incidence.pop(key)
                    assert (
                        old[0] != no and old[1] == -sign and not old[2] and not exposed
                    )
                    interior += 1
                else:
                    incidence[key] = (no, sign, exposed)
                if exposed:
                    if s and axis == 0 and hi and k in [2 * nz, 2 * nz + 1]:
                        cylinder(f, i, dims)
                        turns[i, k] += 1
                        contact = f[0 if k == 2 * nz else -1]
                        assert np.all(
                            contact[:, 2]
                            == (h - r if k == 2 * nz else h) * contact[:, 3]
                        )
                    else:
                        assert boundary(f, dims)
    assert all(o[2] for o in incidence.values())
    for side in range(4):
        for arc in [2 * nz, 2 * nz + 1]:
            assert turns[side, arc] == (nx if side % 2 == 0 else ny)
    aa, bb = a - 2 * r, b - 2 * r
    ideal = float(
        a * b * (h - r) + aa * bb * r + (aa + bb) * pi * r * r / 2 + 8 * r**3 / 3
    )
    assert abs(vol / ideal - 1) < 1e-9
    return dict(
        hexes=len(lines),
        pairs=interior,
        exposed=len(incidence),
        cylinders=sum(turns.values()),
        upper=upper,
        sampled=observed,
        scaled=scaled,
        volume=vol,
        analytic=ideal,
        sha256=sha256(data).hexdigest(),
    )


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    report = {}
    for name, dims, ids in cases():

        def run(k):
            return check_output([EXE, *[str(x * k) for x in dims], *ids])

        data = run(1)
        assert data == run(1)
        report[name] = readback(data, dims, run(2).splitlines())
        print(name, report[name], flush=True)
    OUT.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
