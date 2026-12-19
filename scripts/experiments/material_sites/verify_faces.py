"""Independent numerical readback of serialized clamped NURBS parent faces."""

import json
import itertools
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline
from run import inputs


def matrices(a, b, k):
    def knots(p):
        return np.array([x / y for x, y in p["knots"][k]])

    merged = np.union1d(knots(a), knots(b))
    d = max(a["degrees"][k], b["degrees"][k])
    samples = np.unique(np.linspace(merged[:-1], merged[1:], d + 1))
    return [
        BSpline(knots(p), np.eye(p["shape"][k]), p["degrees"][k], extrapolate=False)(
            samples
        )
        for p in (a, b)
    ]


def audit(a, b):
    if a["id"] != b["id"]:
        raise ValueError("parent mismatch")
    data = []
    for p, M in zip((a, b), zip(*(matrices(a, b, k) for k in range(3)))):
        h = np.array(p["controls"], float).reshape(*p["shape"], 4)
        if h[..., 3].min() <= 0 or h[..., 3].max() != h[..., 3].min():
            raise ValueError("nonpolynomial change")
        data.append(
            np.einsum("ia,jb,kc,abcd->ijkd", *M, h[..., :3] / h[..., 3:], optimize=True)
        )
    delta = np.linalg.norm(data[1] - data[0], axis=3)
    limit = max(
        delta.take(j, axis=k).max() for k, j in itertools.product(range(3), (0, -1))
    )
    if not np.all(np.isfinite(delta)) or limit > 1e-10:
        raise ValueError("face mismatch")
    return limit


if __name__ == "__main__":
    before, _ = inputs()
    after = json.loads(Path("chord/feature.json").read_text())["body"]
    changed = {
        a["id"]: audit(a, b)
        for a, b in zip(before["parents"], after["parents"], strict=True)
        if a != b
    }
    print(
        len(changed),
        "changed parents, largest boundary residual (mm)",
        max(changed.values()),
    )
