"""Offline IGA field checks on an obstructed extruded section."""

import json
from pathlib import Path
import sys
import numpy as np
from parts import part
from cycle_grid import make
from shoulder_fields import fields, sites
from shoulder import evaluate
from iga import solve


def run(k, n, nz, mode, order, symmetry=False):
    p = make(k, n, mode)
    return measure(k, n, nz, mode, order, symmetry, p)


def measure(k, n, nz, mode, order, symmetry, p, spectrum=None):
    z = np.linspace(0, part(k)["H"], nz + 1)
    study = dict(layers=(p, None, z, None), symmetry=symmetry, spectrum=spectrum)
    row, xyz, u = solve(k, n, order, study)
    val = np.vstack((u, xyz.T)).reshape(-1, len(p.free))
    raw = (p.P @ val.T).T.reshape(6, 2 * nz + 1, -1)
    v, g = map(np.array, zip(*(evaluate(p, z, raw, s) for s in sites(k))))
    assert np.max(abs(v[:, 3:] - sites(k))) < 1e-8
    assert np.max(abs(g[:, 3:] - np.eye(3))) < 1e-9
    row.update(fields(k, v[:, :3], g[:, :3]))
    row.update(nz=nz, mode=mode)
    print(mode, row["work"], p.stats, flush=True)
    Path(f"{k}-{mode}-{n}-{order}.json").write_text(json.dumps(row, allow_nan=False))


if __name__ == "__main__":
    for n, nz in [(3, 2), (4, 3), (6, 3)]:
        for mode in ("uniform", "graded", "transfer"):
            run(sys.argv[1], n, nz, mode, 8)
        if n == 4:
            run(sys.argv[1], n, nz, "transfer", 12)
