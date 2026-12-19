"""Frozen station and old-face gates plus a common-pair trace diagnostic."""

from pathlib import Path
import sys
import json
import numpy as np
import domain_fit as domain
import nitsche
from run_overlay import elements
from assess_collar import assess
from assess_nitsche import draw
from traces import evaluate


def supplemental(charts, front, points, ua, ub):
    a, b = elements(charts, front)
    groups = {1: [], 2: []}
    for row in points:
        k, i, j = map(int, row[:3])
        x, _, s, d = evaluate(a[i], row[None, 3:6], ua)
        y, _, t, e = evaluate(b[j], row[None, 6:9], ub)
        groups[k].append(
            [
                np.linalg.norm(s - t),
                np.linalg.norm((s - t) @ nitsche.normal(k)),
                abs(x - y).max(),
                abs(d - e).max(),
            ]
        )
    return {
        key: dict(pairs=len(groups[k]), maxima=np.max(groups[k], axis=0).tolist())
        for key, k in [("cap", 1), ("rear", 2)]
    }


def run(folder):
    base = nitsche.experiment.prepare()
    m, rm, _, s, j, depth = base
    assess(folder, base, nitsche.runs)
    draw(folder)
    out = {}
    for level, q, surface, factors in nitsche.runs:
        _, nodes, charts = domain.retained(m, rm, level)
        f = domain.collar(s, j, depth, level == 2)
        suffix = f"{len(f.parts)}-{surface}"
        points = np.load(folder / f"checks-{suffix}.npy")
        counts = json.loads((folder / f"coverage-{suffix}.json").read_text())
        for factor in factors:
            name = f"{level}-{q}-{factor}"
            with np.load(folder / f"{name}.npz") as raw:
                ua, ub = np.split(raw["u"], [len(nodes)])
            stats = supplemental(charts, f, points, ua, ub)
            assert all(v["pairs"] == counts[k]["pairs"] for k, v in stats.items())
            out[name] = stats
    (folder / "pairs.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
