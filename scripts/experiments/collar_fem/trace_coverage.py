"""Compare sampled collar faces with their own planar area, including zeros."""

from collections import defaultdict
from pathlib import Path
import json
import sys
import numpy as np
import domain_fit as domain
from experiment import prepare
from coupling import paired
from model import quad, maps, shape


def expected(f):
    # Polynomial tangent cross product has constant direction on either
    # plane and bidegree at most five. Integrate with three Gauss points.
    t, w = quad(3, 2)
    area = {1: {}, 2: {}}
    for (i, a, b), cell in f.parts.items():
        h = cell[2]
        if b == 0:
            _, J, _ = maps(shape(np.insert(t, 2, 0.0, axis=1), 64), h)
            area[2][id(cell)] = float(
                w @ np.linalg.norm(np.cross(J[:, 0], J[:, 1]), axis=1)
            )
        if a == len(f.rk) - 2 and all(r[-1][1] == f.s.box[1][1] for r in f.s.strips[i]):
            _, J, _ = maps(shape(np.insert(t, 1, 1.0, axis=1), 64), h)
            area[1][id(cell)] = float(
                w @ np.linalg.norm(np.cross(J[:, 0], J[:, 2]), axis=1)
            )
    return area


def report(area, weights):
    assert weights.keys() <= area.keys()
    exact = np.array(list(area.values()))
    sampled = np.array([weights[i] for i in area])
    miss = sampled == 0
    return dict(
        faces=len(area),
        missing=int(miss.sum()),
        missing_area=float(exact[miss].sum()),
        area=float(exact.sum()),
        sampled=float(sampled.sum()),
        relative_L1=float(abs(sampled - exact).sum() / exact.sum()),
        max_ratio=float(max(sampled / exact)),
    )


def check():
    m, rm, ties, s, j, depth = prepare()
    _, _, charts = domain.retained(m, rm, 2)
    front = domain.collar(s, j, depth, True)
    area = expected(front)
    results = {}
    for order in (14, 20):
        weights = {1: defaultdict(float), 2: defaultdict(float)}
        for k, _, _, cell, _, w in paired(ties, charts, front, order):
            weights[k][id(cell)] += float(w.sum())
        results[order] = {
            name: report(area[k], weights[k]) for k, name in [(1, "cap"), (2, "rear")]
        }
        print(order, results[order], flush=True)
    return results


if __name__ == "__main__":
    (Path(sys.argv[1]) / "coverage.json").write_text(
        json.dumps(check(), indent=2) + "\n"
    )
