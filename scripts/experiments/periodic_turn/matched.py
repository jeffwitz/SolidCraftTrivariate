"""A quarter-turn in the blocked mask alone, before curvature selection."""

import json
from pathlib import Path
import sys
import numpy as np
import inglis
from experiment import measure
from ring import spaces
from elastic import E, NU, imposed, solve


def run(a):
    inglis.check(a, E, NU)
    trace = imposed(a)
    result = {}
    for rotation, name in enumerate(("major", "minor")):
        space = list(spaces(a, True, rotation))[2]
        record = {}
        for q in (6, 9):
            U, info = solve(a, space, trace, q)
            metrics, _ = measure(a, space, U)
            record[str(q)] = dict(**info, **metrics)
        record["sensitivity"] = np.max(
            abs(np.array(record["6"]["tips"]) / record["9"]["tips"] - 1)
        )
        result[name] = record
        print(a, name, record["9"], flush=True)
    if a in (1, 2, 4, 8):
        old = json.loads(Path(f"aspect-{a}.json").read_text())["blocked"][2]
        for q in ("6", "9"):
            for k, v in old[q].items():
                np.testing.assert_allclose(
                    result["major"][q][k], v, rtol=1e-8, atol=1e-10
                )
    major, minor = [r["9"] for r in result.values()]
    gates = {
        "equal_count": major["free"] == minor["free"],
        "numerics": all(
            r["sensitivity"] < 0.002 and max(r[q]["jump"] for q in ("6", "9")) <= 1e-6
            for r in result.values()
        ),
    }
    for key in ("tip_error", "profile"):
        gates[key] = bool(minor[key] < major[key])
        for name, r in result.items():
            gates[name + "_" + key + "_absolute"] = bool(r["9"][key] <= 0.05)
    Path(f"matched-{a}.json").write_text(
        json.dumps(dict(**result, gates=gates), indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    for a in map(int, sys.argv[1:]):
        run(a)
