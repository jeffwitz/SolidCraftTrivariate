"""Check every inclusion on all affected columns; count local basis supports."""

from collections import Counter
from pathlib import Path
import sys
import numpy as np
from axial import Body
from mantle import Transverse, inclusions, shapes
from domain import reference
from axial_solve import rule
from oracle_score import archive


def audit(body):
    d, e = (Transverse(body, k) for k in "de")
    maps = inclusions(d, e)
    cells = d.local
    if cells.keys() != e.local.keys():
        raise ValueError("inconsistent selections")
    functions = (d.parent, e.parent, d, e)
    report = dict(
        section=d.counts,
        scalars=len(d.anchors),
        cells=Counter(
            "plug" if c.plug else ("outer" if rec[0].sign > 0 else "front")
            for c, rec in cells.items()
        ),
        triangles=sum(c.prism for c in cells),
        local_columns={
            f.kind: len(np.unique(np.concatenate([f.cols(c) for c in cells])))
            for f in functions
        },
        slots={f.kind: f.n for f in functions},
        support=Counter(
            map(
                int,
                Counter(
                    int(i) for cap, spec, ids, *_ in cells.values() for i in ids
                ).values(),
            )
        ),
        nested={},
        nodal=0.0,
        remote=0.0,
    )
    for c in body.m.cells:
        if not c.affected:
            continue
        r, _ = rule(c.prism, 3)
        images = {}
        for f in functions:
            _, _, u, g = f.evaluate(c, r)
            images[f] = np.vstack([u, g.transpose(2, 0, 1).reshape(-1, u.shape[1])])
        for small, z, big in maps:
            t = z[big.cols(c)]
            ix = np.union1d(t.indices, small.cols(c))
            err = images[big] @ t[:, ix].toarray()
            err[:, np.searchsorted(ix, small.cols(c))] -= images[small]
            key = small.kind + "_" + big.kind
            report["nested"][key] = max(
                report["nested"].get(key, 0.0), float(abs(err).max())
            )
        if c in cells:
            cap, spec, *_ = cells[c]
            u, _ = shapes(c, cap, spec, reference(c.prism)[2])
            report["nodal"] = max(report["nodal"], float(abs(u).max()))
            end = r.copy()
            end[:, cap.axis] = 1 - cap.end
            u, g = shapes(c, cap, spec, end)
            report["remote"] = max(
                report["remote"], float(abs(u).max()), float(abs(g).max())
            )
    if max(*report["nested"].values(), report["nodal"], report["remote"]) >= 1.0e-8:
        raise ValueError(report)
    return report


if __name__ == "__main__":
    root, key = Path(sys.argv[1]), sys.argv[2]
    result = audit(Body(key))
    print(result)
    archive(root / (key + "-audit.json"), result, "--check" in sys.argv)
