#!/usr/bin/env python3
"""Independent circular-segment volumes with an erased line/circle contact.

An annular boss straddles the stock edge. A later bore removes both
intersections of that edge with the inner circle. Only the two crossings at
the outside of the boss should require the bounded placement mechanism.
"""

from pathlib import Path
import math
import json
import random
import subprocess
import sys
import tempfile

from replay import integral, OLD
from designs import read, contact_certificate, features


def history(r, w, h, zh, dx, dy, turn, scale, margin, px):
    def xy(x, y):
        for _ in range(turn):
            x, y = -y, x
        return [scale * x + dx, scale * y + dy, 0]

    a, b = xy(-40, -8), xy(w, 65)
    corner = [min(p, q) for p, q in zip(a, b)]
    size = [abs(p - q) for p, q in zip(a, b)]
    case = read(OLD / "tube_on_plate.json")
    plate, hub, bore, hole = features(case)
    plate.update(
        corner=corner, length=str(size[0]), width=str(size[1]), height=str(scale * h)
    )
    for f, pos, radius, z in [
        (hub, xy(0, 0), 37.5, zh),
        (bore, xy(0, 0), r, zh),
        (hole, xy(75 + px, 40 + margin), 11, h),
    ]:
        f.update(base=pos, radius=str(scale * radius), height=str(scale * z))
    cap = math.pi * 37.5**2 - (
        37.5**2 * math.acos(8 / 37.5) - 8 * math.sqrt(37.5**2 - 8**2)
    )
    exact = (
        ((40 + w) * 73 - math.pi * 11**2 - cap) * h + math.pi * (37.5**2 - r**2) * zh
    ) * scale**3
    return case, exact


def instance(seed):
    r = random.Random(seed)
    return (
        r.randint(23, 27),
        r.randint(98, 109),
        r.randint(15, 18),
        r.randint(60, 66),
    ), dict(margin=r.randint(-2, 3), px=r.randint(-1, 2))


def trial(exe, source, exact):
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        path = root / "timeline.json"
        path.write_text(json.dumps(source))
        subprocess.run(
            [exe, path, root / "placed", "--oriented"],
            check=True,
            capture_output=True,
            timeout=240,
        )
        data = read(root / "placed.body.json")
        volume = math.fsum(integral(x, 14) for x in data["parents"])
        record = contact_certificate(root)
        if record["count"] != 2 or not abs(volume / exact - 1.0) < 1e-6:
            raise ValueError(f"{record} volume {volume} vs {exact}")
        # A false pin on the later bore would also give a wrong pair of circles.
        for line in (root / "placed.contacts.txt").read_text().splitlines():
            if line.split()[2].strip('"').split("/")[0] != "feature-2":
                raise ValueError("unremoved crossing")
        return volume / exact


def main():
    exe = Path(sys.argv[1]).resolve()
    for i in range(50):
        args, kw = instance(i)
        vals = []
        for pose in [(0, 0, 0, 1), (117, -34, 1, 2), (-9, 65, 2, 0.5)]:
            try:
                vals.append(trial(exe, *history(*args, *pose, **kw)))
            except subprocess.CalledProcessError as e:
                raise RuntimeError(f"seed {i} pose {pose}: {e.stderr}") from e
        if max(vals) - min(vals) > 1e-10:
            raise ValueError(f"seed {i}: inconsistent material {vals}")
        print(i, max(abs(t - 1) for t in vals), flush=True)


if __name__ == "__main__":
    main()
