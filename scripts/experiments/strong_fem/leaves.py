"""Owner-proposed local refinement, corrected marking, and bounded closure."""

import json
from pathlib import Path
import sys
from cycle import measure
from leaf_geometry import setup, check_cover, check_final, nets, tensor_count
from leaf_closure import close
from trace import Plane


def changed(a, b):
    return {i for i, *_ in set(a) ^ set(b)}


def run(k, h, mode="transfer", method="strip", axial=(3,), orders=(8,)):
    tiles, base, start, marked = setup(k, h, mode)
    leaves, passes = close(tiles, marked, method)
    check_cover(leaves, len(tiles))
    p = Plane(nets(tiles, leaves), 1)
    check_final(p, base)
    p.stats.update(
        start=len(start),
        marked=len(marked),
        added=len(leaves) - len(marked),
        passes=passes,
        touched=len(changed(start, leaves)),
        mark_spans=len(changed(start, marked)),
        close_spans=len(changed(marked, leaves)),
        tensor=tensor_count(base, leaves),
    )
    suffix = f"{method}-{mode}-{h:g}"
    print(k, suffix, p.stats, flush=True)
    Path(f"{k}-{suffix}.leaves").write_text(json.dumps(leaves, default=str))
    for nz in axial:
        for q in orders:
            if nz == 3 or q == 8:
                measure(k, 6, nz, f"{suffix}-{nz}", q, True, p)


if __name__ == "__main__":
    for job in sys.argv[1:]:
        if job == "M6":
            from independent_layout import verify_body
            from cycle import run as baseline

            verify_body(job)
            baseline(job, 6, 3, "transfer", 8, True)
            run(job, 2, method="hybrid")
            run(job, 1, method="hybrid", orders=(8, 12))
        elif job == "M5":
            run(job, 2)
            run(job, 1, axial=(3, 5), orders=(8, 12))
            run(job, 0.5)
            run(job, 2, mode="graded")
        elif job == "M4":
            run(job, 2)
            run(job, 1)
        elif job == "bounded":
            run("M5", 1, method="bounded")
        elif job == "M":
            run(job, 2)
            run(job, 2, method="bounded")
        else:
            raise ValueError(job)
