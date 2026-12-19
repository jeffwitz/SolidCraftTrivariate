"""Frozen ladder. Outputs include failures; process success is not a pass."""

import json
from pathlib import Path
import sys
import numpy as np
import inglis
from ring import chart, spaces
from elastic import E, NU, imposed, solve, stress


def measure(a, space, U):
    u = np.arange(4096) / 4096
    z, du, _ = chart(a, u, 0)
    truth = inglis.solution(z, a, E, NU)[1]
    s = stress(a, space, U, u)
    tangent = du / abs(du)
    x, y = tangent.real, tangent.imag
    hoop = s[:, 0] * x * x + s[:, 1] * y * y + 2 * s[:, 2] * x * y
    idx = hoop.argmax()

    def norm(field):
        return np.sqrt(np.sum((field**2 @ [1, 1, 2]) * abs(du)))

    tips = s[::2048, 1]
    n = len(space[0][-1])
    seam = np.arange(n) / n
    jump = np.max(abs(stress(a, space, U, seam, True) - stress(a, space, U, seam)))
    return dict(
        tips=tips.tolist(),
        tip_error=max(abs(tips / (1 + 2 * a) - 1)),
        profile=norm(s - truth) / norm(truth),
        peak=hoop[idx],
        distance=min(abs(z[idx] - a), abs(z[idx] + a)),
        jump=jump,
    ), hoop


def run(a):
    inglis.check(a, E, NU)
    trace = imposed(a)
    log = {}
    curves = {}
    for blocked, name in enumerate(("open", "blocked")):
        log[name] = []
        for depth, space in enumerate(spaces(a, blocked)):
            record = {}
            for q in (6, 9):
                U, info = solve(a, space, trace, q)
                metrics, curve = measure(a, space, U)
                record[str(q)] = dict(**info, **metrics)
            row = record["9"]
            record["sensitivity"] = np.max(
                abs(np.array(record["6"]["tips"]) / row["tips"] - 1)
            )
            log[name].append(record)
            curves[name + str(depth)] = curve
            print(
                a,
                name,
                depth,
                row["free"],
                *(
                    round(row[k], 6)
                    for k in ("tip_error", "profile", "peak", "distance")
                ),
                flush=True,
            )
        while len(log[name]) < 5:
            log[name].append(log[name][-1])
            curves[name + str(len(log[name]) - 1)] = curve
    final = log["open"][-1]["9"]
    gates = {
        key: bool(
            final[key] <= 0.05
            and final[key] < min(log["open"][0]["9"][key], log["blocked"][-1]["9"][key])
        )
        for key in ("tip_error", "profile")
    }
    gates["location"] = bool(a == 1 or final["distance"] <= 0.05)
    gates["numerics"] = all(
        r["sensitivity"] < 0.002 and max(r[q]["jump"] for q in ("6", "9")) <= 1e-6
        for arm in log.values()
        for r in arm
    )
    print(gates, flush=True)
    path = Path(f"aspect-{a}")
    path.with_suffix(".json").write_text(
        json.dumps(dict(**log, gates=gates), indent=2, allow_nan=False) + "\n"
    )
    np.savez_compressed(path.with_suffix(".npz"), **curves)


if __name__ == "__main__":
    for a in map(int, sys.argv[1:]):
        run(a)
