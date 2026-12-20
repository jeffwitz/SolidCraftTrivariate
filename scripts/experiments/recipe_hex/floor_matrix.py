"""Local C0 Bernstein spectrum, fixed shared mantle, free front and back."""

from itertools import product
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
from elastic import element, upper
from maps import nodes, array
from rim_elements import shapes
from sparse_spd import Cholesky


def keys(panel, idx):
    v = [tuple(e[0]) for e in panel.edges]

    def key(i, j):
        return tuple(sorted((v[i], v[j])))

    if panel.tri:
        return [key(i, j) for i, j in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]]
    return [
        key(0, 0),
        key(0, 3),
        key(3, 3),
        key(0, 1),
        idx,
        key(3, 2),
        key(1, 1),
        key(1, 2),
        key(2, 2),
    ]


def basis(tri, q):
    r, w = nodes(q, 3)
    r = r.copy()
    if tri:
        r[:, 0] *= 1 - r[:, 1]
        w = w * (1 - r[:, 1])
        b = shapes(r, None)[0]
    else:
        b = array((2, 2, 2), r)
    return r[:, :2], w, b[1:].transpose(1, 2, 0)


def spectrum(a):
    a = a.tocsr()
    a.sort_indices()
    fac = Cholesky()
    try:
        t = sparse.triu(a, format="csr")
        t.sort_indices()
        fac.factorize(t)
    finally:
        fac.close()
    out = {}
    for tag in ["raw", "scaled"]:
        if tag == "scaled":
            b = sparse.diags(1 / np.sqrt(a.diagonal()))
            a = (b @ a @ b).tocsr()
        pair = []
        for kw in [dict(sigma=0.0), dict(which="LA")]:
            y, x = eigsh(
                a,
                k=1,
                tol=1.0e-11,
                v0=np.random.default_rng(216).normal(size=a.shape[0]),
                **kw,
            )
            if not y[0] > 0 or np.linalg.norm(a @ x - x * y) > 1.0e-7 * y[0]:
                raise ValueError("eigenpair")
            pair.append(y[0])
        out[tag] = dict(low=pair[0], high=pair[1], condition=pair[1] / pair[0])
    return out


def stiffness(f, panels, q, frame):
    locked = set(f.outer) | {(x, x) for edge in f.outer for x in edge}
    pids = [keys(p, i) for i, p in enumerate(panels)]
    free = {}
    rows = []
    cols = []
    coeff = []
    volume = 0.0
    tables = {k: basis(k, q) for k in (False, True)}
    for p, ids in zip(panels, pids):
        uv, w, b = tables[p.tri]
        _, j = p.chart(uv)
        for i, length in enumerate(f.lengths):
            numbering = np.array(
                [
                    -1 if v in locked else free.setdefault((v, k + 2 * i), len(free))
                    for v, k in product(ids, range(3))
                ]
            )
            jac = np.zeros((len(w), 3, 3))
            jac[:, :2, :2] = j
            jac[:, 2, 2] = float(length)
            jac = frame @ jac
            det = np.linalg.det(jac)
            if not (det > 0).all():
                raise ValueError("inverted prism")
            volume += w @ det
            local = np.flatnonzero(numbering >= 0)
            local = local[np.argsort(numbering[local])]
            a = element(b[:, local] @ np.linalg.inv(jac), w * det)
            u, v = upper(len(local))
            rows.append(numbering[local[u]])
            cols.append(numbering[local[v]])
            coeff.append(a)
    i = np.concatenate(rows)
    j = np.concatenate(cols)
    n = 3 * len(free)
    ii, jj = np.indices((3, 3)).reshape(2, 9)
    x = np.concatenate(coeff).reshape(-1, 9)

    # Upper blocks include the complete 3x3 diagonal. Mirror off-block entries only.
    def sparse_blocks(i, j, x):
        return sparse.coo_matrix(
            (x.ravel(), ((3 * i[:, None] + ii).ravel(), (3 * j[:, None] + jj).ravel())),
            shape=(n, n),
        ).tocsr()

    a = sparse_blocks(i, j, x)
    off = i != j
    a += sparse_blocks(i[off], j[off], x[off]).T
    return dict(free=n, volume=volume, **spectrum(a))
