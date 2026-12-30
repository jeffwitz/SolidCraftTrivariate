"""Explanatory control. Keep the same maps and add cubic field stations.

A knot is inserted by exact Boehm insertion in a copy elevated to the
analysis degree. The solver already includes these knots. Verify its
*final* knot multisets against the unmodified calculation.
"""

import argparse
from collections import Counter
from fractions import Fraction
import itertools
import math
from pathlib import Path
import subprocess
import numpy as np
from ledger import read
from finish_spans import candidates
from records import dump
from shoulder import launch, position, STATION, REACH


def anchors(knots, degree):
    # A full-multiplicity break passes through one control. The nearest
    # pair of controls on either side gives the two one-sided tangents.
    values = [Fraction(*q) for q in knots]
    out = {0: Fraction(0), len(knots) - degree - 2: Fraction(1)}
    for t, count in Counter(values).items():
        if 0 < t < 1 and count == degree:
            out[values.index(t) - 1] = t
    return list(out.items())


def directions(parent, theta):
    node = position(theta, 0)
    normal = np.array([math.cos(math.radians(theta)), math.sin(math.radians(theta))])
    c = np.array(parent["controls"], dtype=float).reshape(*parent["shape"], 4)
    xyz = c[..., :3] / c[..., 3, None]
    axes = [
        anchors(kk, degree)
        for kk, degree in zip(parent["knots"], parent["degrees"], strict=True)
    ]
    for corner in itertools.product(*axes):
        idx = tuple(item[0] for item in corner)
        p = xyz[idx]
        r = math.hypot(*p[:2])
        if math.hypot(r - node[0], p[2] - node[2]) > REACH:
            continue
        for axis, (_, b) in enumerate(corner):
            for sign in (-1, 1):
                other = list(idx)
                other[axis] += sign
                if not 0 <= other[axis] < xyz.shape[axis]:
                    continue
                q = xyz[tuple(other)] - p
                meridian = np.array([p[:2] @ q[:2] / r, q[2]])
                length = np.linalg.norm(meridian)
                if length <= 1e-8 * np.linalg.norm(q):
                    continue
                kind = (
                    "tangent" if abs(meridian @ normal) < 1e-8 * length else "interior"
                )
                yield axis, b, sign, kind


def marks(model, baseline, family, depth, stations):
    extensions = set()
    for i, parent in enumerate(model["parents"]):
        for theta in stations:
            for a, b, sign, kind in directions(parent, theta):
                # --contacts refines both sides of each tangent join as well.
                if theta == STATION and family not in (kind, "both"):
                    continue
                axis = baseline["knots"][i][a]
                h = min(abs(x - float(b)) for x in axis if sign * (x - float(b)) > 0)
                width = Fraction(h).limit_denominator(10000)
                if abs(width - h) > 1e-12:
                    raise ValueError("unrecognised split")
                for j in range(1, depth + 1):
                    t = b + sign * width / (2**j)
                    extensions.add((i, a, t.numerator, t.denominator))
    if not extensions:
        raise ValueError("no stations marked")
    return sorted(extensions)


def compare(old, new):
    if (
        new["parents"] != old["parents"]
        or new["degrees"] != old["degrees"]
        or abs(new["volume"] / old["volume"] - 1) > 1.0e-6
    ):
        raise ValueError("different degrees, volume or parent count")
    changes = []
    for i, (before, after) in enumerate(zip(old["knots"], new["knots"], strict=True)):
        for a, (u, v) in enumerate(zip(before, after, strict=True)):
            removed = Counter(u) - Counter(v)
            added = Counter(v) - Counter(u)
            if removed or added:
                changes.append(
                    dict(
                        parent=i,
                        axis=a,
                        removed=list(removed.elements()),
                        added=list(added.elements()),
                    )
                )
    if not changes:
        raise ValueError("no field refinement")
    return changes


def trial(binary, body, data, out, family, depth, stations, label):
    if family == "boundary":
        inserts = candidates(read(body), data, depth, len(stations) > 1)
    else:
        inserts = marks(read(body), data, family, depth, stations)
    copy = out / f"{label}.body.json"
    payload = "".join(" ".join(map(str, row)) + "\n" for row in inserts)
    subprocess.run(
        [binary, "--insert", body, copy], input=payload, text=True, check=True
    )
    file = out / f"{label}.json"
    launch(
        binary,
        copy,
        {key: data[key] for key in ["resolve", "spacing"]},
        data["order"],
        file,
        addresses=data["addresses"],
        extra=[t for h in (0.1, 0.01, 0.001) for t in (h, -h, 90 - h, 90 + h)],
    )
    changes = compare(data, read(file))
    print(
        "directions changed",
        len(changes),
        "old knots lost",
        sum(len(c["removed"]) for c in changes),
        flush=True,
    )
    dump(out / f"{label}.diff.json", dict(insertions=inserts, changes=changes))


if __name__ == "__main__":
    opt = argparse.ArgumentParser(description=__doc__)
    opt.add_argument("binary", type=Path)
    opt.add_argument("body", type=Path)
    opt.add_argument("baseline", type=Path)
    opt.add_argument("out", type=Path)
    opt.add_argument("depth", type=int)
    opt.add_argument(
        "families", choices=["interior", "tangent", "both", "boundary"], nargs="+"
    )
    opt.add_argument("--contacts", action="store_true")
    args = opt.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    for family in args.families:
        points = [0, STATION, 90] if args.contacts else [STATION]
        tag = f"{args.baseline.stem}-{family}-{args.depth}" + (
            "-endpoints" if args.contacts else ""
        )
        trial(
            args.binary.resolve(),
            args.body,
            read(args.baseline),
            args.out,
            family,
            args.depth,
            points,
            tag,
        )
