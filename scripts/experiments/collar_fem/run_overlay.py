"""Repeat the frozen elasticity systems with only face quadrature changed."""

import json
from pathlib import Path
import sys
import numpy as np
import overlay
import nitsche


def elements(charts, front):
    return ([v for chart in charts for v in chart.values()], list(front.parts.values()))


def rule(folder):
    def quadrature(ties, charts, front, q):
        log = {}
        a, b = elements(charts, front)
        idx = {id(c): i for i, c in enumerate(a)}
        idy = {id(c): i for i, c in enumerate(b)}
        checks = []
        for k, left, u, right, v, w in overlay.common(ties, charts, front, q, log):
            # Keep one high-weight interior point from every chart pair
            # for a supplementary raw jump check after solving.
            i = w.argmax()
            checks.append([k, idx[id(left)], idy[id(right)], *u[i], *v[i]])
            yield k, left, u, right, v, w
        tag = f"{len(b)}-{q}"
        (folder / f"coverage-{tag}.json").write_text(json.dumps(log, indent=2) + "\n")
        np.save(folder / f"checks-{tag}.npy", np.array(checks))

    return quadrature


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    nitsche.run(folder, rule(folder))
