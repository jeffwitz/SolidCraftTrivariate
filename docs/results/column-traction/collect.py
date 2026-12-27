"""Probe both native parents from the unmodified solver. Distances in mm."""

import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import sys
import numpy as np


def bounds(domain):
    return [n / d for n, d in domain]


def point(parents, side, t, s):
    p = parents[side["parent"]]
    (a, b), (c, d) = map(bounds, side["domain"])
    uv = [a + t * (b - a)]
    uv.insert(side["axis"], int(side["upper"]))
    z0, z1 = [v[2] / v[3] for v in (p["controls"][0], p["controls"][-1])]
    return [*uv, z0 + (c + s * (d - c)) * (z1 - z0)]


def grid(data):
    parents = {p["id"]: p for p in data["parents"]}
    x, w = np.polynomial.legendre.leggauss(6)
    points = [((a + 1 + 2 * j) / 4, b / 4) for j in (0, 1) for a, b in zip(x, w)]
    samples = [(t, s, u * v) for (t, u), (s, v) in itertools.product(points, repeat=2)]
    samples += [
        (t, s, 0.0)
        for t in (0, 0.0625, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 0.9375, 1)
        for s in (0, 0.125, 0.375, 0.625, 0.875, 1)
    ]
    for i, link in enumerate(data["interfaces"]):
        o = link["orientation"]
        assert not o["swap"] and not o["flip_second"]
        for t, s, weight in samples:
            a, b = link["first"], link["second"]
            assert a["axis"] < 2 and b["axis"] < 2
            yield [
                i,
                t,
                s,
                weight,
                *point(parents, a, t, s),
                *point(parents, b, 1 - t if o["flip_first"] else t, s),
            ]


def probe(solver, body, data, grid, h):
    records = []
    # Respect Linux argument length limits. Every batch solves the identical system.
    for start in range(0, len(grid), 4200):
        batch = grid[start : start + 4200]
        cmd = [solver, "--faces", "feature-1", "feature-3", "1"]
        for row in batch:
            link = data["interfaces"][int(row[0])]
            for side, j in (("first", 4), ("second", 7)):
                cmd.extend(
                    ["--at", link[side]["parent"], *map(str, row[j : j + 3].tolist())]
                )
        result = subprocess.run([*cmd, str(h), body], capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError(result.stderr[-600:])
        info = result.stdout.strip().rsplit(" ", 8)[1:]
        if not start:
            baseline = info
            print(h, info, flush=True)
        assert info == baseline
        count = 0
        for line in result.stderr.splitlines():
            if line.startswith("sample "):
                x, u, sigma = json.loads("[" + line[7:].replace("] [", "],[") + "]")
                records.append(x + u + sigma)
                count += 1
        assert count == 2 * len(batch)
        print(h, start + len(batch), flush=True)
    records = np.array(records).reshape(-1, 2, 15)
    assert np.isfinite(records).all()
    return records, baseline


if __name__ == "__main__":
    solver, body, out = map(Path, sys.argv[1:])
    assert (
        hashlib.sha256(body.read_bytes()).hexdigest()
        == "786f347b8a2cc4b749187c4e0db141698048be716ccf5b3955998c413a53d5d6"
    )
    data = json.loads(body.read_text())
    g = np.array(list(grid(data)))
    assert g.shape == (92 * 210, 10)
    out.mkdir(exist_ok=True)
    for h in (4, 3, 2):
        records, info = probe(solver, body, data, g, h)
        np.savez_compressed(out / f"h{h}.npz", samples=g, result=records, info=info)
