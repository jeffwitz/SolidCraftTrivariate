"""Synthetic exact fixtures. Coordinates in mm. No product construction."""

from controls import ratio, encode
from pathlib import Path
from fractions import Fraction as F
import numpy as np, json

half = F(1, 2)
angles = [(0, 4, 4), (2, 4, 4), (4, 3, 5), (6, 2, 6), (8, 0, 8)]
inner = [(0, 3), (3 * half, 3), (3, 3), (3, 3 * half), (3, 0)]


def make(case, treated):
    pocket = case == "pocket"
    limit = 7 if treated else 5
    parents = []
    walls = []
    interfaces = []
    body = dict(
        schema="native_nurbs_body_v1",
        embedded_edges=[],
        parents=parents,
        boundary_regions=walls,
        interfaces=interfaces,
    )
    flips = {}

    def parent(name, H, signs, breaks):
        sx, sy = signs
        H[..., 0] *= sx
        H[..., 1] *= sy
        flips[name] = sx * sy < 0
        if flips[name]:
            H = H[::-1]
        deg = [
            n - 1 - len(ks) if not ks else (n - 1) // (len(ks) + 1)
            for n, ks in zip(H.shape, breaks)
        ]
        knots = [
            [ratio(0)] * (d + 1)
            + [ratio(k) for k in ks for _ in range(d)]
            + [ratio(1)] * (d + 1)
            for d, ks in zip(deg, breaks)
        ]
        parents.append(
            dict(
                id=name,
                shape=list(H.shape[:-1]),
                degrees=deg,
                knots=knots,
                controls=encode(H),
            )
        )

    def region(name, axis, side, a=0, b=1, c=0, d=1):
        if flips[name]:
            if axis == 0:
                side = not side
            else:
                a, b = 1 - b, 1 - a
        return dict(
            parent=name,
            axis=axis,
            upper=bool(side),
            domain=[[ratio(a), ratio(b)], [ratio(c), ratio(d)]],
        )

    def join(a, b, reverse=False):
        f = lambda r: flips[r["parent"]] and r["axis"] != 0
        interfaces.append(
            dict(
                first=a,
                second=b,
                orientation=dict(
                    swap=False, flip_first=f(a) ^ f(b) ^ reverse, flip_second=False
                ),
            )
        )

    def wall(role, *args):
        walls.append(
            dict(
                feature=role,
                lineage=dict(operation_id=role, role=role),
                metadata={},
                region=region(*args),
            )
        )

    def ring(idx, high):
        H = np.empty(
            (5 if pocket else 2, 2 if high else 5, 4 if high else 3, 4), object
        )
        for i, j, k in np.ndindex(H.shape[:3]):
            z = ([0, 3, limit, 11] if high else [0, 3, 5])[k]
            x = 10 - 5 * j if high else [16, 14, 12, 11, 10][j]
            if treated and not high and k == 2 and j >= 3:
                x = 10
                if j == 4:
                    z = 7
            w = 1 if high or j >= 3 else 2
            if pocket:
                a, b, h = angles[i]
                r = 20 - x
                X, Y = a * r, b * r
                if not high and j < 2:
                    A, B = inner[i]
                    X = F((2 - j) * A * h + j * a * 8, 2)
                    Y = F((2 - j) * B * h + j * b * 8, 2)
                H[i, j, k] = [X * w, Y * w, z * h * w, h * w]
            else:
                y = [0, 5 + F(7, 20) * (x - 10), 10][idx + i]
                H[i, j, k] = [x * w, y * w, z * w, w]
        return H

    signs = [(1, 1), (-1, 1), (-1, -1), (1, -1)] if pocket else [(1, 1)] * 2
    for i, sig in enumerate(signs):
        L, H, C = [f"{p}{i}" for p in "LHC"]
        ang = [half] if pocket else []
        parent(L, ring(i, False), sig, [ang, [half], [F(3, limit)]])
        parent(H, ring(i, True), sig, [ang, [], [F(3, 11), F(limit, 11)]])
        join(region(L, 1, 1), region(H, 1, 0, 0, 1, 0, F(limit, 11)))
        for name in L, H:
            wall("base", name, 2, 0)
        wall("top", H, 2, 1)
        wall("side", H, 1, 1)
        wall("riser", H, 1, 0, 0, 1, F(limit, 11), 1)
        wall("floor", L, 2, 1, 0, 1, 0, half)
        wall("fillet" if treated else "floor", L, 2, 1, 0, 1, half, 1)
        if pocket:
            g = np.empty((3, 3, 3, 4), object)
            for a, b, k in np.ndindex(3, 3, 3):
                wt = angles[a][2] * angles[4 - b][2]
                g[a, b, k] = [
                    a * 3 * half * wt,
                    b * 3 * half * wt,
                    [0, 3, 5][k] * wt,
                    wt,
                ]
            parent(C, g, sig, [[], [], [F(3, limit)]])
            wall("floor", C, 2, 1)
            wall("base", C, 2, 0)
            join(region(L, 1, 0, 0, half), region(C, 1, 1))
            join(region(L, 1, 0, half, 1), region(C, 0, 1), True)
        else:
            for name in L, H:
                wall("end", name, 0, i)
            wall("end", L, 1, 0)
    if pocket:
        for i, j, axis in [(0, 1, 0), (1, 2, 1), (2, 3, 0), (3, 0, 1)]:
            for p in "LH":
                join(region(p + str(i), 0, axis), region(p + str(j), 0, axis))
            join(region("C" + str(i), axis, 0), region("C" + str(j), axis, 0))
    else:
        for p in "LH":
            join(region(p + "0", 0, 1), region(p + "1", 0, 0))
    if case == "end":
        # Separate design material below z=3, present before treatment too.
        for high, name, z in [(False, "L", limit), (True, "H", 11)]:
            h = ring(1, high)[:, :, :2].copy()
            for u, y in enumerate((10, 14)):
                h[u, ..., 1] = h[u, ..., 3] * y
            shelf = name + "2"
            parent(shelf, h, (1, 1), [[], [] if high else [half], []])
            base = region(name + "1", 0, 1)
            (end_face,) = [w["region"] for w in walls if w["region"] == base]
            end_face["domain"][1][0] = ratio(F(3, z))
            join(region(name + "1", 0, 1, 0, 1, 0, F(3, z)), region(shelf, 0, 0))
            wall("base", shelf, 2, 0)
            wall("shelf", shelf, 2, 1)
            wall("end", shelf, 0, 1)
            wall("side", shelf, 1, int(high))
        join(region("L2", 1, 1), region("H2", 1, 0))
    return body


if __name__ == "__main__":
    for c in ("step", "pocket", "end"):
        for active in (False, True):
            b = make(c, active)
            Path(c + ("" if active else "-sharp") + ".body.json").write_text(
                json.dumps(b, sort_keys=True, separators=(",", ":"))
            )
