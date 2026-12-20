"""Physical traction jumps from two one-sided gradients in a common face frame."""

from collections import Counter
from functools import lru_cache
import json
from pathlib import Path
import sys
from time import perf_counter
import numpy as np
from maps import Field, gauss, physical, lift, array, tensor, constitutive, line
from space import load, orient, Space


@lru_cache(None)
def tables(order, n, side, p, level):
    t, w = gauss(order)
    t = ((np.arange(n)[:, None] + t) / n).ravel()
    u = np.array(np.meshgrid(t, t, indexing="ij")).reshape(2, -1).T
    a = np.insert(u, side[0], float(side[1]), axis=1)
    ww = np.tile(w, n) / n
    return (
        np.outer(ww, ww).ravel(),
        array(p, a),
        array((2, 2, 2), a),
        array((1, 1, 1), a),
        tensor([line(2**level)] * 3, a),
    )


def side_data(field, e, s, q, n):
    mesh = field.space.mesh
    net = mesh.nets[e]
    p = tuple(d - 1 for d in net.shape[:3])
    w, m, b, h, shape = tables(q, n, s, p, field.space.levels[e])
    y, j = physical(net, m)
    v, r = lift(y, j, b, h, field.c[e])
    g = field.g[mesh.corners[e].ravel()].reshape(24, -1)
    d = shape @ field.coeff[e]
    u = d[0] + v @ g
    stress = constitutive((d[1:].transpose(1, 2, 0) + g.T @ r) @ np.linalg.inv(j), field.lame)
    a, i = s
    normal = (2 * i - 1) * np.cross(j[:, :, (a + 1) % 3], j[:, :, (a + 2) % 3])
    area = np.linalg.norm(normal, axis=1)
    traction = (stress @ (normal / area[:, None])[:, :, None])[:, :, 0]
    return w * area, y, u, traction


def indicators(field, q=3):
    mesh = field.space.mesh
    levels = field.space.levels
    mark = np.zeros(len(levels))
    out = []
    for e, s, f, t, k in mesh.pairs:
        n = 2 ** max(levels[e], levels[f])
        w, x, a, u = side_data(field, e, s, q, n)
        z, y, b, v = side_data(field, f, t, q, n)
        ix = orient(np.arange(len(z)).reshape(n * q, n * q), k).ravel()
        if max(abs(x - y[ix]).max(), abs(w - z[ix]).max()) > 1e-8:
            raise ValueError("face mismatch")
        trac = np.linalg.norm(u + v[ix], axis=1)
        h = float(w @ np.square(trac))
        mark[[e, f]] += h
        out.append((w.sum(), h, trac.max(), abs(a - b[ix]).max()))
    area, z, peak, gap = np.array(out).T
    if not np.all(np.isfinite(out)) or gap.max() > 1e-8:
        raise ValueError("discontinuous field")
    return mark, dict(
        area=area.sum(),
        rms_mpa=np.sqrt(z.sum() / area.sum()),
        max_mpa=peak.max(),
        max_gap_mm=gap.max(),
        worst_pair=int(peak.argmax()),
    )


def recover(mesh, path):
    d = np.load(path)
    return Field(Space(mesh, d["levels"]), d["u"])


def run(root, names):
    mesh = load()
    for tag in names:
        start = perf_counter()
        field = recover(mesh, root / (tag + ".npz"))
        m, stats = indicators(field)
        if tag == "L1q4":
            np.save(root / "indicator.npy", m)
            ids = np.flatnonzero(field.space.levels)
            choose = ids[np.argsort(-m[ids], kind="stable")[:160]]
            stats["selected_faces"] = Counter(
                t for e in choose for t in mesh.tags[e].values()
            )
            stats["selected"] = choose.tolist()
        stats["time_s"] = perf_counter() - start
        print(tag, {k: v for k, v in stats.items() if k != "selected"}, flush=True)
        (root / (tag + "-jump.json")).write_text(
            json.dumps(stats, indent=2, allow_nan=False) + "\n"
        )


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2:])
