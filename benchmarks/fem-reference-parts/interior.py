"""Supplementary finite rays from the three fillet stations, in the meridian."""

import math
import numpy as np


def stations(joint):
    for start in (0, joint, 90):
        a = math.radians(start)
        x, y = 30 - 5 * math.cos(a), 105 - 5 * math.sin(a)
        for turn in range(-75, 76, 25):
            d = a + math.radians(turn)
            for ratio in [0.01, 0.001, 0.0001, 0.00001]:
                h = 5 * ratio
                yield dict(
                    station=start,
                    ray=turn,
                    h=h,
                    r=x - h * math.cos(d),
                    z=y - h * math.sin(d),
                )
        if start in (0, 90):
            for delta in (0.1, 0.01, 0.001):
                h = 5 * math.radians(delta)
                yield dict(
                    station=start,
                    ray="wall",
                    h=h,
                    r=x + (h if start else 0),
                    z=y + (0 if start else h),
                )


def inverse(r, z):
    def ungrade(value):
        return 2 * value / (math.sqrt(0.01 + 3.6 * value) + 0.1)

    if z > 105:
        return 3, (r - 20) / 5, ungrade((z - 105) / 95)
    if r > 30:
        return 5, ungrade((r - 30) / 20), (z - 95) / 5
    x, y = 30 - r, 105 - z
    return 0, 2 * math.atan2(y, x) / math.pi, math.hypot(x, y) / 5 - 1


def coordinates(patches, witness):
    r, z = witness["r"], witness["z"]
    p, u, v = inverse(r, z)
    m, n, f = patches[p]
    if min(u, v) < 0 or max(u, v) > 1 or math.dist(f(u, v)[:2], (r, z)) > 1.0e-11:
        raise ValueError(f"unmatched interior point {witness}")
    x, y = m * u, n * v
    i, j = min(math.floor(x), m - 1), min(math.floor(y), n - 1)
    return p, i, j, x - i, y - j


def rotate_point(w, azimuth):
    theta = math.radians(azimuth)
    return w["r"] * math.cos(theta), w["r"] * math.sin(theta), w["z"]


def compare(label, data, reference, scale, reach):
    from stress import rotate, tensor, principal, vm

    witnesses = reference["inspection"]
    count = len(witnesses)
    if len(data["inside"]) != len(data["azimuths"]) * count:
        raise ValueError("incomplete interior check")
    ref = tensor([w["stress"] for w in witnesses])
    for i, phi in enumerate(data["azimuths"]):
        group = data["inside"][i * count : (i + 1) * count]
        for point, w in zip(group, witnesses, strict=True):
            if not point or math.dist(point["at"], rotate_point(w, phi)) > reach:
                raise ValueError("different meridional points")
        trial = rotate(tensor([t["stress"] for t in group]), phi)
        diff = abs(trial - ref).max(axis=(1, 2))
        pv = abs(principal(trial) - principal(ref))
        mv = abs(vm(trial) - vm(ref))
        sets = {}
        for j, w in enumerate(witnesses):
            sets.setdefault((w["station"], w["ray"] == "wall"), []).append(j)
        for (station, wall), ids in sets.items():
            idx = np.array(ids)
            worst = idx[np.argmax(diff[idx])]
            yield dict(
                run=label,
                azimuth=phi,
                station=station,
                zone="wall" if wall else "inside",
                count=len(idx),
                component_pct=100 * diff[worst] / scale,
                worst_ray=witnesses[worst]["ray"],
                distance_mm=witnesses[worst]["h"],
                parent=group[worst]["parent"],
                principal_pct=100 * pv[idx].max() / scale,
                vm_pct=100 * mv[idx].max() / scale,
            )
