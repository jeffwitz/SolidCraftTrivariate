"""Read back full-space hierarchy inclusions at common resolution, without solving."""

from collections import Counter
from pathlib import Path
import sys
import json
import numpy as np
from scipy.sparse import csr_matrix
from space import load, marks, Space, refine
from jumps import side_data, recover
from space import orient


def assemble_extraction(s, levels):
    # Stack all local open-spline coefficient rows at the comparison resolution.
    rows, cols, coeff = [], [], []
    offset = 0
    for e, (ids, t) in enumerate(s.maps):
        assert levels[e] >= s.levels[e]
        for lev in range(s.levels[e], levels[e]):
            t = refine(lev) @ t
        i, j = np.nonzero(t)
        rows.append(i + offset)
        cols.append(ids[j])
        coeff.append(t[i, j])
        offset += len(t)
    return csr_matrix(
        (np.concatenate(coeff), (np.concatenate(rows), np.concatenate(cols))),
        shape=(offset, s.n),
    )


def inclusion(coarse, fine):
    if np.any(coarse.levels > fine.levels):
        raise ValueError("not a refinement")
    a = assemble_extraction(coarse, fine.levels)
    b = assemble_extraction(fine, fine.levels)
    # Every active function has a unit row on a coarsest incident cell.
    unit = np.flatnonzero(np.diff(b.indptr) == 1)
    i = b.indptr[unit]
    assert np.all(b.data[i] == 1)
    idx = np.full(fine.n, -1, int)
    idx[b.indices[i]] = unit
    assert idx.min() >= 0
    p = a[idx]
    if (b @ p - a).nnz != 0:
        raise ValueError("failed coefficient inclusion")
    if p[~fine.free][:, coarse.free].nnz != 0:
        raise ValueError("violated clamp")
    # Vertex values, hence the entire nonpolynomial correction, stay fixed.
    nv = len(fine.mesh.x)
    assert p[:nv].nnz == nv and np.all(p.diagonal()[:nv] == 1)
    assert np.all(p.sum(axis=1) == 1) and p.data.min() >= 0
    return dict(
        rows=b.shape[0],
        columns=b.shape[1],
        prolongation_nnz=p.nnz,
        coefficients_identical=True,
        clamp_preserved=True,
        unchanged_vertices=nv,
    )


def uniform(s, level):
    # For 2**level spans, open Q2 has that many interior coefficients per axis.
    assert s.levels.max() == 0
    cost = Counter(len(k) for k in s.mesh.owners)
    # Owner order is not the THB numbering: classify via local incidence instead.
    fixed = set()
    for (ids, _), entities in zip(s.maps, s.mesh.star):
        fixed.update(entities[~s.free[ids]])
    constrained = Counter(len(s.mesh.owners[i]) for i in fixed)
    return 3 * sum(
        (cost[2**d] - constrained[2**d]) * (2 ** (d * level)) for d in range(4)
    )


def peak(field, report):
    mesh = field.space.mesh
    e, s, f, t, k = mesh.pairs[report["worst_pair"]]
    n = 2 ** max(field.space.levels[e], field.space.levels[f])
    q = 3
    _, x, _, a = side_data(field, e, s, q, n)
    _, _, _, b = side_data(field, f, t, q, n)
    index = orient(np.arange(len(x)).reshape(n * q, n * q), k).ravel()
    d = np.linalg.norm(a + b[index], axis=1)
    i = d.argmax()
    assert abs(d[i] - report["max_mpa"]) < 1e-10
    return dict(
        pair=[e, f],
        keys=[mesh.keys[e], mesh.keys[f]],
        tags=[sorted(mesh.tags[v].values()) for v in (e, f)],
        xyz_mm=x[i].tolist(),
    )


def audit(root):
    mesh = load()
    cut = marks(mesh)
    ind = np.load(root / "indicator.npy")
    eligible = np.flatnonzero(cut)
    selected = eligible[np.argsort(-ind[eligible], kind="stable")[:160]]
    assert (
        selected.tolist()
        == json.loads((root / "L1q4-jump.json").read_text())["selected"]
    )
    levels = cut.copy()
    levels[selected] += 1
    a = Space(mesh, cut * 0)
    b = Space(mesh, cut)
    c = Space(mesh, levels)
    result = dict(
        pairs=len(mesh.pairs),
        uniform_free=[uniform(a, i) for i in range(3)],
        L0_L1=inclusion(a, b),
        L1_L2=inclusion(b, c),
        peaks={},
    )
    assert result["uniform_free"][0] == a.nfree
    for tag in ["L0q4", "L1q4", "L0q6", "L2q4", "L2q6"]:
        stat = json.loads((root / f"{tag}-jump.json").read_text())
        f = recover(mesh, root / f"{tag}.npz")
        assert np.array_equal(f.space.levels, np.minimum(levels, int(tag[1])))
        assert np.isfinite(f.u).all() and not np.any(f.u[~f.space.free])
        result["peaks"][tag] = peak(f, stat)
    return result


if __name__ == "__main__":
    path = Path(sys.argv[1])
    data = audit(path)
    (path / "hierarchy.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
