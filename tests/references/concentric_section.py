"""Extract homogeneous X,Z cubics from the audited straight entry section."""

from fractions import Fraction
import json
from pathlib import Path
import sys
import numpy as np
from native_turn import candidates, DIGEST
from run import require


def section_clearance(body, walls):
    # Full-face bounds suffice even when the exposed domain is a subrectangle.
    # Use exact projected controls, not just vertices or a tessellation.
    pp = {p["id"]: p for p in body["parents"]}

    def face(p, axis, end):
        c = np.array(p["controls"], object).reshape(*p["shape"], 4)
        q = np.take(c, -int(end), axis=axis).reshape(-1, 4)
        assert min(q[:, 3]) > 0
        return np.array(
            [[Fraction(v, w) for v in (x, y, z)] for x, y, z, w in q], object
        )

    rim = {(p["id"], 1, s) for p, s in walls}
    q = np.vstack([face(pp[k], a, e) for k, a, e in rim])
    # Both walls could advance by 1.8 mm plus a micrometer each.
    margin = 2 * Fraction(1801, 1000)
    for item in body["boundary_regions"]:
        f = item["region"]
        key = f["parent"], f["axis"], int(f["upper"])
        if key in rim:
            continue
        c = face(pp[key[0]], *key[1:])
        if min(c[:, 1]) <= -20 <= max(c[:, 1]):
            assert any(
                min(c[:, a]) - max(q[:, a]) > margin
                or min(q[:, a]) - max(c[:, a]) > margin
                for a in (0, 2)
            ), key


def export(source):
    body = json.loads(require(source, DIGEST))["body"]
    walls = next(candidates(body))[-1]
    section_clearance(body, walls)
    for side in (1, 0):
        rows = []
        for p, s in walls:
            if s != side:
                continue
            assert p["degrees"] == [3, 1, 1]
            knots = p["knots"][0]
            assert all(
                knots.count(k) == (4 if k in [[0, 1], [1, 1]] else 3) for k in knots
            )
            c = np.array(p["controls"], object).reshape(*p["shape"], 4)[:, s, :, :]
            q = c[:, :, [0, 2, 3]]
            assert np.array_equal(q[:, 0], q[:, 1])
            assert np.all(c[:, 0, 1] > -20 * q[:, 0, 2]) and np.all(
                c[:, 1, 1] < -20 * q[:, 1, 2]
            )
            rows.extend(q[i : i + 4, 0] for i in range(0, len(q) - 1, 3))
        rows.sort(key=lambda r: r[0, 0] / r[0, 2])
        if not side:
            rows = [r[::-1] for r in rows[::-1]]
        for r in rows:
            print(*r.ravel())


if __name__ == "__main__":
    export(Path(sys.argv[1]))
