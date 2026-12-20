"""Full-solid Q2/triangle solve on the retained pressure-graded mesh."""

import json
from pathlib import Path
from time import perf_counter
import resource
import sys
import numpy as np
from rim_space import Mixed
from rim_assembly import block, keys, element
from rim_elements import pieces, rule, evaluate
from imposed import equilibrate, observe
from travel import target


def assemble(root, m, mode, q):
    info = json.loads((root / "retained.json").read_text())
    index = np.load(root / "index.npy")
    data = np.load(root / "data.npy")
    volume = err = cond = 0.0
    lower = np.inf
    counts = [0, 0]
    for sec in m.sectors:
        ids = sec.cols
        rows = np.searchsorted(index, keys(ids, m.n))
        np.testing.assert_array_equal(index[rows], keys(ids, m.n))
        for k in pieces(sec, mode):
            x, w, d = rule(k, q, sec.signs)
            y, j, b, g = evaluate(sec, x, k)
            det = np.linalg.det(j @ d)
            if not (det > 0).all():
                raise ValueError("inverted round")
            err = max(
                err,
                abs(b.sum(1) - 1).max(),
                abs(g.sum(1)).max(),
                abs(b @ m.affine[ids] - y).max(),
                abs(m.affine[ids].T @ g - np.eye(3)).max(),
            )
            data[rows] += element(g, w * det)
            volume += w @ det
            counts[int(k is not None)] += 1
            cond = max(cond, np.linalg.cond(j @ d).max())
            lower = min(lower, det.min())
    if not err < 1e-8:
        raise ValueError(("affine", err))
    info.update(
        wedges=counts[0],
        tets=counts[1],
        hexes=len(m.s.maps) - len(m.removed),
        affine_max=max(err, info["affine"]),
        volume=volume + info["retained_volume"],
        rim_volume=volume,
        sample_cond=cond,
        sample_det=lower,
    )
    return block(index, m, data), np.load(root / "load.npy"), info


def solve(root, mode, q):
    from rim_split import Split

    m = Split() if mode == "R" else Mixed()
    d = target()["d"]
    k, f, info = assemble(root, m, mode, q)
    print(mode, q, info, flush=True)
    for load in "PU":
        start = perf_counter()
        args = (
            (f, np.zeros_like(m.lift), np.zeros_like(m.mask))
            if load == "P"
            else (np.zeros_like(f), m.lift, m.mask)
        )
        u, sol = equilibrate(k, m, *args)
        sol["solve_s"] = perf_counter() - start
        sol["trace"] = observe(m.s, m.matrix @ u, set(m.patch), d, 7)
        sol.update(
            info,
            target_mm=d,
            order=q,
            peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        )
        tag = mode + load + str(q)
        print(tag, sol, flush=True)
        (root / (tag + ".json")).write_text(
            json.dumps(sol, indent=2, allow_nan=False) + "\n"
        )
        if sol["peak_KiB"] > 15 * 1024**2 or sol["free"] > m.s.nfree - int(
            m.mask.sum()
        ) * (load == "U"):
            raise ValueError("resources")
        np.savez_compressed(root / (tag + ".npz"), u=u)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    solve(Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]))
