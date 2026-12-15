"""Offline T-junction diagnostic. Slide a shared split in a two-span chart."""

import json
from pathlib import Path
import numpy as np
from affine_space import basis, orient, prepare, rule
from native_analysis.traction_jump import face_pairs


def slide(r, speed):
    """Fraction of the outward neighbour consumed by the moving split."""
    if not np.isfinite(speed) or speed <= 0 or np.any((r < 0) | (r > 1)):
        raise ValueError("positive finite speed on a unit interval required")
    t = r * speed
    return (t / (1 + t)) * ((1 - r) ** 2 / (1 + t))


def remap(r, y, speed, left_width, right_width):
    """Coordinate relative to the old knot, increasing into the neighbour."""
    if min(left_width, right_width) <= 0 or np.any(
        (y < -left_width) | (y > right_width)
    ):
        raise ValueError("outside the two adjacent spans")
    shift = right_width * slide(r, speed)
    tent = np.where(y < 0, 1 + y / left_width, 1 - y / right_width)
    return y + shift * tent


def fit(source, into, normal, tangent):
    """Resolve the required inward derivative using the receiving one-sided jet."""
    v = np.linalg.solve(into, source[..., None])[..., 0]
    if np.any(v[:, normal] <= 0):
        raise ValueError("opposed charts")
    rates = v[:, tangent] / v[:, normal]
    speed = np.mean(rates)
    if speed <= 0 or not np.isfinite(speed):
        raise ValueError("no positive slide into the adjacent span")
    x = into[:, :, normal]
    t = into[:, :, tangent]

    def mismatch(direction):
        cross = np.linalg.norm(np.cross(source, direction), axis=1)
        return float(
            np.max(
                cross
                / (np.linalg.norm(source, axis=1) * np.linalg.norm(direction, axis=1))
            )
        )

    return dict(
        speed=float(speed),
        before=mismatch(x),
        after=mismatch(x + speed * t),
        scale=float(np.median(v[:, normal])),
    )


def inspect(cells, a, b, o, adj, t, side):
    i, k, s = a
    j, h, u = b
    c = cells[adj]
    if cells[j]["native_parent_id"] != c["native_parent_id"]:
        raise ValueError("split crosses parent")
    for d in range(3):
        prev, nxt = cells[j]["domain"][d], c["domain"][d]
        mismatch = prev[side] != nxt[1 - side] if d == t else prev != nxt
        if mismatch:
            raise ValueError("different span domains")

    def columns(n):
        xx = np.zeros((n, 3))
        xx[:, h], xx[:, t] = u, 1 - side
        xx[:, 3 - h - t] = (np.arange(n) + 0.5) / n
        uv = np.delete(xx, h, axis=1)
        uv[:, t - int(t > h)] = side
        # o maps the receiving face to the source face.
        yy = np.insert(orient(uv, o), k, s, axis=1)
        x, _, J = basis(c, xx)
        y, _, K = basis(cells[i], yy)
        pts = x @ c["field_xyz"]
        diff = pts - y @ cells[i]["field_xyz"]
        if np.max(abs(diff)) > 1e-10 * np.max(np.ptp(pts, axis=0)):
            raise ValueError("edge mismatch")
        J[:, :, h] *= 1 - 2 * u
        J[:, :, t] *= 2 * side - 1
        return (2 * s - 1) * K[:, :, k], J

    d = fit(*columns(9), h, t)
    src, dest = columns(17)
    target = dest[:, :, h] + d["speed"] * dest[:, :, t]
    d["heldout"] = float(
        np.max(
            np.linalg.norm(src - d["scale"] * target, axis=1)
            / np.linalg.norm(src, axis=1)
        )
    )

    def scaled_det(matrix):
        lengths = np.linalg.norm(matrix, axis=1)
        if np.any(lengths == 0):
            raise ValueError("singular edge frame")
        return float(np.min(abs(np.linalg.det(matrix / lengths[:, None, :]))))

    d["original_quality"] = scaled_det(dest)
    moved = dest.copy()
    moved[:, :, h] = target
    d["moved_quality"] = scaled_det(moved)
    # Independent one-sided secant through the actual second chart.
    step = np.sqrt(np.finfo(float).eps) / max(1, d["speed"])
    xx = np.zeros((len(src), 3))
    xx[:, 3 - h - t] = (np.arange(len(src)) + 0.5) / len(src)
    xx[:, h], xx[:, t] = u, 1 - side
    v0 = basis(c, xx)[0]
    xx[:, h] += (1 - 2 * u) * step
    xx[:, t] += (2 * side - 1) * remap(step, 0.0, d["speed"], 1.0, 1.0)
    net = np.asarray(c["field_xyz"])
    secant = (basis(c, xx)[0] - v0) @ (net - net[0]) / step
    d["secant_error"] = float(
        np.max(np.linalg.norm(secant - target, axis=1) / np.linalg.norm(target, axis=1))
    )
    if not np.all(np.isfinite(list(d.values()))):
        raise ValueError("nonfinite edge diagnostic")
    if d["before"] <= 1e-8:
        d["status"] = "already aligned"
    elif d["heldout"] > 1e-8 or d["secant_error"] > 1e-6:
        d["status"] = "incompatible edge jet"
    elif d["moved_quality"] < d["original_quality"]:
        d["status"] = "receiver quality loss"
    elif d["after"] >= d["before"]:
        d["status"] = "no alignment benefit"
    else:
        d["status"] = "edge candidate only"
    d.update(source=a, receiver=b, neighbor=adj, axis=t, side=side)
    return d


def contrast(cells, pair):
    """Chart-only indicators on open faces, including internal knots."""
    a, b, o, _ = pair
    uv = rule(7, 2)[0]
    cols = []
    quality = []
    for (i, k, s), x in ((a, uv), (b, orient(uv, o))):
        jac = basis(cells[i], np.insert(x, k, s, axis=1))[2]
        lengths = np.linalg.norm(jac, axis=1)
        if np.any(lengths == 0):
            return dict(first=a, second=b, reason="singular sampled frame")
        unit = jac / lengths[:, None, :]
        quality.append(float(np.min(abs(np.linalg.det(unit)))))
        cols.append((1 - 2 * s) * jac[:, :, k])
    x, y = cols
    ratio = -np.vdot(x, y) / np.vdot(y, y)
    error = np.linalg.norm(x + ratio * y, axis=1) / np.linalg.norm(x, axis=1)
    return dict(
        first=a,
        second=b,
        quality=quality,
        scale=float(ratio),
        mismatch=float(np.max(error)),
    )


def scan(body, cells):
    pairs = list(face_pairs(body, cells))
    neighbors = {}
    for a, b, o, _ in pairs:
        if not any(o.values()) and a[1] == b[1] and a[2] != b[2]:
            neighbors[a], neighbors[b] = b[0], a[0]
    for a, b, o, _ in pairs:
        if cells[a[0]]["native_parent_id"] == cells[b[0]]["native_parent_id"]:
            continue
        rev = dict(o)
        if o.get("swap"):
            rev.update(
                flip_first=o.get("flip_second", False),
                flip_second=o.get("flip_first", False),
            )
        for recv, src, orient_map in ((a, b, o), (b, a, rev)):
            j, h, u = recv
            for t in set(range(3)) - {h}:
                for side in (0, 1):
                    adj = neighbors.get((j, t, side))
                    if adj is None:
                        continue
                    try:
                        yield inspect(cells, src, recv, orient_map, adj, t, side)
                    except (ValueError, np.linalg.LinAlgError) as err:
                        yield dict(
                            source=src, receiver=recv, neighbor=adj, reason=str(err)
                        )


if __name__ == "__main__":
    import sys

    folder = Path(sys.argv[1])
    body = json.loads((folder / "feature.json").read_bytes())["body"]
    cells = json.loads((folder / "auto.json").read_bytes())["sampled_cells"]
    parents = {p["id"]: p for p in body["parents"]}
    for c in cells:
        prepare(parents[c["native_parent_id"]], c)
    faces = [contrast(cells, pair) for pair in face_pairs(body, cells)]
    print(
        json.dumps(
            dict(faces=faces, edges=list(scan(body, cells))), allow_nan=False, indent=2
        )
    )
