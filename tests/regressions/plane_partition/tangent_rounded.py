#!/usr/bin/env python3
"""Regressions for moved endpoints, including two kinds of partial separator."""

import csv
from fractions import Fraction
from math import fsum
from pathlib import Path
import random
import subprocess
import sys
import tempfile

from replay import integral, read, transform
from tangent import swept_operand_bound
from tangent_generated import draw
from designs import features
import json


def placements(seed, gap=0):
    raw, volume = draw(seed, 0, 1, 0, 0, gap)
    # First round the original sketch, then rotate the exported points by
    # a quarter-turn without introducing a second source of angular error.
    theta = random.Random(437164 + seed).uniform(1.0, 359.0)
    sample = transform(raw, theta)
    for angle, scale, x, y in [(0, 1, 0, 0), (90, 2, 11, -7), (270, 3, -12, 43)]:
        yield transform(sample, angle, x, y, scale), volume * scale**3


def squared(x, y):
    return sum((a - b) ** 2 for a, b in zip(x, y))


def moved(case, result):
    stock, _, left, right, *_ = features(case)
    # Half of the web's endpoints are on circular supports. The
    # opposite endpoints must remain on the incident radial lines.
    sk = stock["sketch"]
    positions = [tuple(Fraction(str(v)) for v in x["pos"]) for x in sk["points"]]
    pairs = {}
    for curve in sk["curves"]:
        u, v = [positions[curve[k]] for k in ("a", "b")]
        for a, b in ((u, v), (v, u)):
            pairs.setdefault(a, []).append(b)
    changes = {}
    with (result / "changes.tsv").open() as f:
        for record in csv.DictReader(f, delimiter="\t"):
            x, y, X, Y = [Fraction(record[k]) for k in ("x", "y", "X", "Y")]
            p = (x, y)
            q = (X, Y)
            if p in changes or p not in pairs:
                raise ValueError("unaccounted endpoint")
            bound = min(squared(p, z) for z in pairs[p])
            if not squared(p, q) * 10**12 <= Fraction(record["local_mm2"]) <= bound:
                raise ValueError("movement exceeds an adjacent segment budget")
            changes[p] = q
    if len(changes) != len(pairs):
        raise ValueError("incomplete endpoint record")
    for hub in (left, right):
        center = tuple(Fraction(str(v)) for v in hub["base"][:2])
        r2 = Fraction(hub["radius"]) ** 2
        hit = [p for p, x in changes.items() if squared(x, center) == r2]
        if len(hit) != 1:
            raise ValueError("no unique exact point on the circle")
        (p,) = hit
        v = changes[p]
        if squared(p, v) * 10**12 > r2:
            raise ValueError("movement exceeds the disk budget")
        x, y = v[0] - center[0], v[1] - center[1]
        directions = [(changes[u][0] - v[0], changes[u][1] - v[1]) for u in pairs[p]]
        if not any(x * b == y * a and x * a + y * b < -r2 for a, b in directions):
            raise ValueError("radial side not preserved")
        if not any(x * a + y * b > 0 for a, b in directions):
            raise ValueError("tangent enters the hub")
    return swept_operand_bound(case, changes)


def run(tools, case, volume, refuse=False):
    with tempfile.TemporaryDirectory() as work:
        source = Path(work) / "source.json"
        out = source.parent / "adjusted"
        data = json.dumps(case).encode()
        source.write_bytes(data)
        p = subprocess.run(
            [tools / "audit_tangent_columns", source, out],
            capture_output=True,
            timeout=240,
        )
        if source.read_bytes() != data:
            raise ValueError("source changed")
        if refuse:
            if p.returncode != 1 or not p.stderr.startswith(b"Error: ") or out.exists():
                raise RuntimeError(f"unverified rejection {p.stderr[-300:]!r}")
            return
        if p.returncode:
            raise RuntimeError(p.stderr[-400:])
        change = moved(case, out)
        body = out / "review.body.json"
        check = subprocess.run(
            [tools / "audit_column_faces", body],
            capture_output=True,
            timeout=180,
            check=True,
        )
        a = json.loads(check.stdout)
        if 6 * a["cells"] != a["paired_faces"] * 2 + a["exterior_faces"]:
            raise ValueError("unpaired face")
        observed = fsum(integral(parent, 12) for parent in read(body)["parents"])
        # The analytic oracle precedes both input rounding and movement.
        if abs(observed / volume - 1) > 1.0e-6 or change > volume * 1.0e-6:
            raise ValueError("unresolved material")
        return abs(observed / volume - 1)


def main(tools, count=50):
    for gap in (1, -1):
        for case, volume in placements(0, gap):
            run(tools, case, volume, True)
    for seed in range(count):
        try:
            errors = [run(tools, case, volume) for case, volume in placements(seed)]
        except Exception as e:
            raise RuntimeError(f"seed {seed}") from e
        print(seed, max(errors), flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]), *map(int, sys.argv[2:]))
