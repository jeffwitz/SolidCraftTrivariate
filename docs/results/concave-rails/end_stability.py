"""Paired graded reference meshes. The original classification is immutable."""

import json
import math
from pathlib import Path
import numpy as np
from end_tet import generate, system, locate, gm
from probe import probes, iga, report
from transfer_check import sample, read, relative, shelf_field


def run(h, small, cap):
    def size(dim, tag, x, y, z, current):
        d = (
            abs(math.hypot(x - 12, z - 7) - 2)
            if x <= 12 and z <= 7
            else min(math.hypot(x - 10, z - 7), math.hypot(x - 12, z - 5))
        )
        return min(
            current,
            h,
            small + 0.45 * min(d, math.hypot(y - 10, z - 3)),
            cap + 0.45 * math.hypot(max(0, 10 - y), max(0, z - 3)),
        )

    x, t, tri, lookup = generate(h, size)
    free = int(3 * sum(x[:, 2] >= 1e-8) - sum((x[:, 1] < 1e-8) & (x[:, 2] >= 1e-8)))
    print(h, len(x), len(t), free, flush=True)
    name = f"graded-{h}"
    if free > 450000:
        Path(name + ".json").write_text(json.dumps(dict(free=free, skip=True)))
        gm.finalize()
        return
    u, cfg = system(x, t, tri)
    print(h, cfg, flush=True)
    P = np.load("end-fem-0.5.npz")["P"]
    U, S, inside, bad = locate(P, lookup, x, u, t)
    cfg.update(outside=int(sum(~inside)), max_barycentric_excess=bad)
    np.savez_compressed(name + ".npz", P=P, U=U, S=S, inside=inside)
    Path(name + ".json").write_text(json.dumps(cfg, indent=2))
    print(h, cfg, flush=True)
    gm.finalize()


def compare():
    data = probes("step", "cubic")
    p = "transfer-end-12-6"
    it, u, S, fresh, xyz, station, _ = iga(p, data)
    interior = fresh & (data[it, 6] == 5)
    results = {}
    for h in (0.75, 0.6):
        name = f"graded-{h}"
        if read(name).get("skip"):
            continue
        r = dict(np.load(name + ".npz"))
        U, T = sample("end", r, it, station, xyz)
        energy = read(name)["energy"]

        def metrics(a, b, base, e):
            out = report(b, T, data[it], "end")
            out.update(
                energy_pct=100 * abs(e / energy - 1),
                displacement_pct=relative(a[interior], U[interior]),
                shelf_pct=relative(base, r["U"][-125:]),
            )
            return out

        results[h] = metrics(u, S, shelf_field(p, r["P"][-125:]), read(p)["energy"])
        if h == 0.75:
            coarse = (U, T, r["U"][-125:], energy)
        elif 0.75 in results:
            results["stability"] = metrics(*coarse)
    Path("graded-report.json").write_text(json.dumps(results, indent=2))
    print(results, flush=True)


if __name__ == "__main__":
    run(0.75, 0.18, 0.43)
    run(0.6, 0.12, 0.33)
    compare()
