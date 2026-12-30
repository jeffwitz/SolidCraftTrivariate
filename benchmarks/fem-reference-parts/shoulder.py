"""Independent probes for one clamped, hollow shaft and regular ring controls."""

import argparse
import itertools
import json
import math
from pathlib import Path
import subprocess
import numpy as np
import interior

from meridian import STATION, angles

HERE = Path(__file__).resolve().parent
CASE = json.loads((HERE / "cases" / "calculix_stepped_shaft.json").read_text())
AZIMUTHS = (0.0, 17.0, 31.0)
REACH = 1.0e-7


def position(theta, phi):
    t, p = map(math.radians, (theta, phi))
    r = 30 - 5 * math.cos(t)
    z = 105 - 5 * math.sin(t)
    # Optional one-sided contact witnesses continue along the straight walls.
    if theta < 0:
        r, z = 25, 105 - 5 * t
    elif theta > 90:
        r, z = 30 + 5 * (t - math.pi / 2), 100
    return r * math.cos(p), r * math.sin(p), z


def grid(extra=()):
    contacts = {t for h in (0.1, 0.01, 0.001) for t in (h, -h, 90 - h, 90 + h)}
    return sorted(set(angles()) | set(extra) | contacts)


def inputs(path):
    body = json.loads(path.read_text())
    # End faces found from the end conditions of every homogeneous control.
    # Do not constrain the annular ledge at z=100.
    ids = {}
    for i, p in enumerate(body["parents"]):
        c = np.array(p["controls"], dtype=float).reshape(*p["shape"], 4)
        ids[p["id"]] = c[..., 2] / c[..., 3]

    def plane(z):
        faces = []
        for i, row in enumerate(body["boundary_regions"]):
            s = row["region"]
            edge = ids[s["parent"]].take(-int(s["upper"]), axis=s["axis"])
            if np.all(edge == z):
                faces.append(str(i))
        if not faces:
            raise ValueError(f"missing support or end plane {z}")
        return ",".join(faces)

    return plane(0), plane(200)


def corners(path):
    """Read the three Jacobian columns at each control-cube vertex on the x+ seam."""
    ans = []
    for parent, p in enumerate(json.loads(path.read_text())["parents"]):
        c = np.array(p["controls"], dtype=float).reshape(*p["shape"], 4)
        xyz = c[..., :3] / c[..., 3, None]
        for bits in itertools.product((0, 1), repeat=3):
            idx = tuple(-b for b in bits)
            if np.linalg.norm(xyz[idx] - position(STATION, 0.0)) > REACH:
                continue
            v = []
            for i, b in enumerate(bits):
                j = list(idx)
                j[i] = -2 if b else 1
                w = xyz[tuple(j)] - xyz[idx]
                v.append(w / np.linalg.norm(w))
            mat = np.array(v)
            angle = [
                math.degrees(math.atan2(e[2], e[0])) % 360
                for e in mat
                if abs(e[1]) < 1.0e-8
            ]
            if len(angle) != 2:
                raise ValueError("not a meridional endpoint")
            inside = abs((angle[1] - angle[0] + 180) % 360 - 180)
            ans.append(
                dict(
                    addr=(parent, *bits),
                    sector=inside,
                    normalized_det=float((-1) ** sum(bits) * np.linalg.det(mat)),
                )
            )
    return ans


def launch(binary, body, setting, order, dest, extra=(), addresses=()):
    step = CASE["steps"][0]
    params = [
        binary,
        body,
        *inputs(body),
        step["loads"][0]["pressure"],
        CASE["young"],
        CASE["poisson"],
        setting["spacing"],
        setting["resolve"],
        order,
        REACH,
    ]
    queries = [(a, b) for b in AZIMUTHS for a in grid(extra)]
    pts = [position(a, b) for a, b in queries]
    samples = [
        interior.rotate_point(w, b)
        for b in AZIMUTHS
        for w in interior.stations(STATION)
    ]
    addresses = list(addresses)
    payload = "\n".join(" ".join(map(str, p)) for p in pts + samples + addresses) + "\n"
    child = subprocess.run(
        list(map(str, params)),
        input=payload,
        text=True,
        capture_output=True,
        timeout=2400,
    )
    if child.returncode:
        raise RuntimeError(child.stderr[-2000:] or f"exit {child.returncode}")
    result, *rows = map(json.loads, child.stdout.splitlines())
    if len(rows) != len(pts) + len(samples) + len(addresses):
        raise ValueError("lost sample")
    missing = []
    for i, (query, x, point) in enumerate(
        zip(queries, pts, rows[: len(pts)], strict=True)
    ):
        if point is None:
            missing.append(i)
        elif math.dist(x, point["at"]) > REACH:
            raise ValueError(f"inverse error at {query}")
    inside = rows[len(pts) : len(pts) + len(samples)]
    for i, (x, point) in enumerate(zip(samples, inside, strict=True)):
        if point is None:
            missing.append(f"interior-{i}")
        elif math.dist(x, point["at"]) > REACH:
            raise ValueError(f"inverse error at interior-{i}")
    result.update(
        **setting,
        order=order,
        angles=grid(extra),
        azimuths=AZIMUTHS,
        points=rows[: len(pts)],
        addresses=addresses,
        inside=inside,
        direct=rows[len(pts) + len(samples) :],
        missing=missing,
    )
    with dest.open("x") as f:
        json.dump(result, f, allow_nan=False)
    print(
        dest.name,
        result["free"],
        result["energy"],
        len(missing),
        "unresolved",
        flush=True,
    )
    if missing:
        raise ValueError(f"missing probes {missing}")


def original(binary, body, dest):
    witnesses = corners(body)
    print(witnesses, flush=True)
    (dest / "corner.json").write_text(json.dumps(witnesses))
    addresses = [row["addr"] for row in witnesses]
    plan = CASE["iga"] + [dict(resolve="native_uniform", spacing=s) for s in (12, 8, 6)]
    for i, run in enumerate(plan):
        launch(binary, body, run, 8, dest / f"original-{i}.json", addresses=addresses)
    # The parent solver admits quadrature orders 4 to 12.
    for q in (6, 12):
        launch(
            binary,
            body,
            plan[1],
            q,
            dest / f"original-1-q{q}.json",
            addresses=addresses,
        )


if __name__ == "__main__":
    opt = argparse.ArgumentParser(description=__doc__)
    opt.add_argument("binary", type=Path)
    opt.add_argument("body", type=Path)
    opt.add_argument("out", type=Path)
    args = opt.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    original(args.binary.resolve(), args.body, args.out)
