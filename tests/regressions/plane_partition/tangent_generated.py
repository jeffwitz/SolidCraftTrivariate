#!/usr/bin/env python3
"""Independent volume oracle for a web between two tangent annular bosses."""

import json
from math import fsum, pi
from pathlib import Path
import random
import subprocess
import sys
import tempfile

from replay import integral, read, OLD
from designs import features


def draw(seed, turn, scale, dx, dy, gap=0):
    rng = random.Random(18376 + seed)
    length = rng.randrange(55, 66)
    width = rng.randrange(101, 114)
    thick = rng.randrange(11, 14)
    height = rng.randrange(33, 40)
    radius = rng.randrange(16, 20)
    bore = rng.randrange(8, 11)
    assert 2 * radius < length and thick < height

    def xy(x, y):
        for _ in range(turn):
            x, y = -y, x
        return [scale * x + dx, scale * y + dy, 0]

    base = read(OLD / "lever_tangent_top.json")
    stock, first, second, left, right = features(base)
    a = xy(0, 0)
    b = xy(length, width)
    stock.update(
        corner=[min(p, q) for p, q in zip(a, b)],
        length=str(abs(a[0] - b[0])),
        width=str(abs(a[1] - b[1])),
        height=str(thick * scale),
    )
    for f, x, r in (
        (first, 0, radius),
        (second, length, radius),
        (left, 0, bore),
        (right, length, bore),
    ):
        f.update(
            base=xy(x, width - radius - gap),
            radius=str(r * scale),
            height=str(height * scale),
        )
    # Exactly half of each outside disk overlaps the web. Both bores
    # penetrate the full boss height (including any overlap with the web).
    expected = (
        thick * width * length
        + 2 * pi * ((height - thick / 2) * radius**2 - height * bore**2)
    ) * scale**3
    return base, expected


def check_tips(case, body, stdout):
    """Both contact points are exact control vertices of planar end caps."""
    stock, first, second, _, _ = features(case)
    x, y, z = stock["corner"]
    xmax = x + int(stock["length"])
    ymax = y + int(stock["width"])
    tips = set()
    for boss in (first, second):
        u, v, _ = boss["base"]
        r = int(boss["radius"])
        for a, b in [(u + r, v), (u - r, v), (u, v - r), (u, v + r)]:
            if a in (x, xmax) and b in (y, ymax):
                tips.add((a, b, z + int(stock["height"])))
    if len(tips) != 2 or " 2 isolated vertices" not in stdout:
        raise ValueError(f"unverified contact classification {tips} {stdout}")
    for parent in body["parents"]:
        m, n, k = parent["shape"]
        for i in [0, m - 1]:
            for j in [0, n - 1]:
                for q in [0, k - 1]:
                    X, Y, Z, W = parent["controls"][(i * n + j) * k + q]
                    for point in tuple(tips):
                        if (X, Y, Z) == tuple(a * W for a in point):
                            tips.discard(point)
    if tips:
        raise ValueError(f"moved material corners {tips}")


def main(binary, count=50):
    poses = [(0, 1, -17, 4), (1, 2, 10, -8), (3, 3, -23, 18)]
    for gap in (1, -1):
        for pose in poses:
            case, _ = draw(0, *pose, gap)
            with tempfile.TemporaryDirectory() as work:
                source = Path(work) / "history.json"
                source.write_text(json.dumps(case))
                before = source.read_bytes()
                out = Path(work) / "result"
                p = subprocess.run(
                    [binary, source, out], capture_output=True, timeout=120
                )
                if (
                    p.returncode != 1
                    or not p.stderr.startswith(b"Error: ")
                    or out.exists()
                    or before != source.read_bytes()
                ):
                    raise RuntimeError(f"unverified rejection {p.stderr[-300:]!r}")
    for seed in range(count):
        errors = []
        for pose in poses:
            case, expected = draw(seed, *pose)
            with tempfile.TemporaryDirectory() as work:
                source = Path(work) / "history.json"
                source.write_text(json.dumps(case))
                out = Path(work) / "result"
                result = subprocess.run(
                    [binary, source, out], capture_output=True, text=True, timeout=240
                )
                if result.returncode:
                    raise RuntimeError(f"{seed} {pose} {result.stderr[-300:]}")
                check_tips(case, read(out / "review.body.json"), result.stdout)
                if (out / "vertices.txt").read_text().strip() == "[]":
                    raise ValueError("missing contact rail endpoints")
                body = read(out / "review.body.json")
                v = fsum(integral(p, 14) for p in body["parents"])
                if abs(v / expected - 1) > 1e-9:
                    raise ValueError((seed, pose, v, expected))
                errors.append(abs(v / expected - 1))
        print(seed, max(errors), flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]), *map(int, sys.argv[2:]))
