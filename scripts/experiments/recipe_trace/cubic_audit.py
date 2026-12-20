"""Check every mapped column on affected cells, not just plotted fields."""

import json
from pathlib import Path
import sys
import numpy as np
from axial import Body, Trial
from axial_solve import rule
from cubic import Cubic, transfers


def audit(body):
    b, one = Trial(body, "b"), Trial(body, "1")
    c, s = Cubic(body, "c"), Cubic(body, "s")
    bc, ds, sc = transfers(body)
    results = dict(
        cells=0,
        neighbors=0,
        extensions=0,
        lines=body.lines,
        layer_slots={k.kind: k.n for k in (b, one, c, s)},
        nested={},
    )
    for cell in body.m.cells:
        if not cell.affected:
            continue
        results["cells"] += 1
        results["neighbors"] += int(not cell.plug)
        results["extensions"] += int(not cell.plug and len(c.tables[cell][2]) > 0)
        r, _ = rule(cell.prism, 3)
        maps = {}
        for f in (b, one, c, s):
            _, _, u, g = f.evaluate(cell, r)
            maps[f] = np.vstack([u, g.transpose(2, 0, 1).reshape(-1, u.shape[1])])
        for small, z, big in ((b, bc, c), (one, ds, s), (s, sc, c)):
            name = small.kind + "_" + big.kind
            t = z[big.cols(cell)]
            union = np.union1d(t.indices, small.cols(cell))
            expect = maps[big] @ t[:, union].toarray()
            expect[:, np.searchsorted(union, small.cols(cell))] -= maps[small]
            results["nested"][name] = max(
                float(abs(expect).max()), results["nested"].get(name, 0.0)
            )
    if max(results["nested"].values()) >= 1.0e-8:
        raise ValueError(results)
    return results


if __name__ == "__main__":
    root, key = Path(sys.argv[1]), sys.argv[2]
    result = audit(Body(key))
    print(result)
    (root / (key + "-audit.json")).write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
