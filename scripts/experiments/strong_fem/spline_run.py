"""Strong Q3 planar restriction on a two-level extrusion."""

import json
from pathlib import Path
import sys
import numpy as np
from spline_body import verify
from spline_geometry import sections
from cross_trace import layers
from level_run import patch_test
from shoulder import sample
from iga import solve


def run(k, n, order):
    d = verify(k)
    study = layers(d, n, False, sections, 3)
    study["audit"] = lambda K, xyz: patch_test(K, xyz, d["V"])
    row, xyz, u = solve(k, n, order, study)
    row.update(sample(k, study, np.vstack((u, xyz.T))))
    print(k, n, order, row["work"], row["patch_test"], flush=True)
    Path(f"{k}-nested-{n}-{order}.json").write_text(json.dumps(row, allow_nan=False))


if __name__ == "__main__":
    for case in sys.argv[1:]:
        for n, q in [(2, 8), (3, 8), (3, 12)]:
            run(case, n, q)
