"""One shared unchanged hex assembly. Reduced rows use the rectangular leg restrictions."""

from pathlib import Path
import sys
import json
from time import perf_counter
import numpy as np
from scipy import sparse
from maps import transforms, interpolant, tabulate
from elastic import keys, element
from rim_space import Mixed


def hexes(m, e):
    indptr, indices = m.matrix.indptr, m.matrix.indices
    for sub, ids, t in transforms(m.s, e):
        pos = indptr[ids]
        if np.all(indptr[ids + 1] - pos == 1):
            cols = indices[pos]
            order = np.argsort(cols)
            yield sub, cols[order], t[:, order]
        else:
            c = m.matrix[ids]
            if not np.all(np.diff(c.indptr) > 0):
                raise ValueError("dangling coefficient")
            cols, inv = np.unique(c.indices, return_inverse=True)
            b = np.zeros((len(ids), len(cols)))
            b[np.repeat(np.arange(len(ids)), np.diff(c.indptr)), inv] = c.data
            yield sub, cols, t @ b


def structure(m):
    rows = [keys(sec.cols, m.n) for sec in m.sectors]
    for e in range(len(m.s.maps)):
        if e not in m.removed:
            rows.extend(keys(k, m.n) for _, k, _ in hexes(m, e))
    return np.unique(np.concatenate(rows))


def block(K, m, vals):
    row, col = np.divmod(K, m.n)
    starts = np.r_[0, np.bincount(row, minlength=m.n).cumsum()].astype(np.int32)
    k = sparse.bsr_matrix((vals, col.astype(np.int32), starts), shape=(3 * m.n,) * 2)
    assert np.array_equal(k.indices[starts[:-1]], np.arange(m.n))
    return k


def run(root, split=False):
    from rim_split import Split

    start = perf_counter()
    m = Split() if split else Mixed()
    s = m.s
    print(
        "mixed:",
        len(m.sectors),
        sum(z.tapered for z in m.sectors),
        m.master,
        m.nfree,
        m.mask.sum(),
        flush=True,
    )
    K = structure(m)
    print("block entries", len(K), flush=True)
    a = np.zeros((len(K), 3, 3))
    f = np.zeros((m.n, 3))
    vol = area = err = 0.0
    for e, net in enumerate(s.mesh.nets):
        if e in m.removed:
            continue
        n = 2 ** int(s.levels[e])
        c = interpolant(net)
        top = [side for side, tag in s.mesh.tags[e].items() if tag == "top"]
        for sub, ids, t in hexes(m, e):
            g, w = tabulate(net, c, n, sub, 4, t)
            vol += w.sum()
            a[np.searchsorted(K, keys(ids, m.n))] += element(g, w)
            err = max(err, abs(g.sum(1)).max())
            err = max(err, abs(m.affine[ids].T @ g - np.eye(3)).max())
            for side in top:
                if sub[side[0]] == side[1] * (n - 1):
                    b, surf = tabulate(net, c, n, sub, 4, t, side)
                    f[ids, 2] -= surf @ b
                    area += surf.sum()
    print("retained", area, vol, err, flush=True)
    if err >= 1e-8:
        raise ValueError("affine or constant")
    np.save(root / "index.npy", K)
    np.save(root / "data.npy", a)
    np.save(root / "load.npy", f)
    info = dict(
        retained_volume=vol, area=area, affine=err, seconds=perf_counter() - start
    )
    (root / "retained.json").write_text(json.dumps(info, indent=2) + "\n")
    print(info, flush=True)


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2:] == ["R"])
