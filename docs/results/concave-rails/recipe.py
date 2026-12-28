"""External ring study, open C0 Bézier elements, rational restrictions, no CAD edits."""

from fractions import Fraction as F
from mesh import spans, restrict, digest
from functools import lru_cache
from itertools import product
import numpy as np, json
import scipy.sparse as sp


def cuts(n, grade=0, end=1):
    t = [F(i, n) for i in range(n + 1)]
    for _ in range(grade):
        k = 1 if end else 0
        t.append((t[-1] + t[-2]) / 2 if k else (t[0] + t[1]) / 2)
        t.sort()
    assert all(i < j for i, j in zip(t, t[1:])) and t[0] == 0 and t[-1] == 1
    return tuple(zip(t, t[1:]))


@lru_cache(None)
def matrix(d, seg):
    r = restrict(d, seg)
    if d == 1:
        r = np.stack([r[0], (r[0] + r[1]) / 2, r[1]])
    assert r.shape == (3, 3) or r.shape == (3, 2)
    return np.asarray(r, float)


def clustered(n, end=1):
    t = [(F(i, n) + 4 * F(i, n) ** 2) / 5 for i in range(n + 1)]
    if end:
        t = [1 - x for x in t[::-1]]
    return tuple(zip(t, t[1:]))


def candidate(n, end=1):
    ts = [F(i, n) for i in range(n + 1)]
    ts = [(t + 19 * t**4) / 20 for t in ts]
    if end:
        ts = [1 - x for x in ts[::-1]]
    return tuple(zip(ts, ts[1:]))


def strip_only(n, end=1):
    return candidate(n) if end else clustered(n, 0)


def distribution(trial):
    return {False: clustered, True: candidate, "strip": strip_only}[trial]


def build(
    stem, n, grade, along=None, quarter=False, local=0, graded=False, spacing=clustered
):
    assert n >= 1 and grade >= 0
    path = stem + ".body.json"
    before = digest(path)
    b = json.load(open(path))
    if stem.startswith("slot-") or stem == "boss":
        return slot(stem, n, grade, along, quarter, local, graded, spacing)
    pocket = stem == "pocket"
    assert n and local and along and graded
    vgr = [cuts(n), spacing(local), spacing(n, 0), cuts(along)]
    wgr = [cuts(n), spacing(local), spacing(n, 0)]
    assert stem in ("step", "pocket", "end")
    ug = cuts(along or n)
    pieces = []
    points = {}
    nodes = {}
    seams = {}
    for pid, ix, H in spans(b):
        du, dv, dw = np.array(H.shape[:3]) - 1
        if pocket and pid[1] != "0":
            continue
        sector = ix[0] // du if pocket else int(pid[1])
        j = {"L": 0, "H": 2, "C": 3}[pid[0]] + ix[1] // dv
        l = ix[2] // dw
        offv = 2 * sum(map(len, vgr[:j]))
        offw = 2 * sum(map(len, wgr[:l]))
        for ii, u in enumerate(ug):
            for jj, v in enumerate(vgr[j]):
                for kk, w in enumerate(wgr[l]):
                    net = np.einsum(
                        "ai,bj,ck,ijkd->abcd",
                        matrix(du, u),
                        matrix(dv, v),
                        matrix(dw, w),
                        H.astype(float),
                        optimize=True,
                    )
                    net = net.reshape(27, 4)
                    assert np.min(net[:, 3]) > 0
                    xyz = net[:, :3] / net[:, 3:]
                    tags = []
                    for t, (a, c, d) in enumerate(product(range(3), repeat=3)):
                        I = 2 * (sector * along + ii) + a
                        J = 2 * jj + c
                        T = offw + kk * 2 + d
                        idx = (I, offv + J, T)
                        if j == 3:
                            if J == 2 * along:
                                idx = (I, 0, T)
                            elif I == 2 * along:
                                idx = (4 * along - J, 0, T)
                            else:
                                idx = (I, -1 - J, T)
                        tag = nodes.setdefault(idx, len(nodes))
                        tags.append(tag)
                        assert (
                            np.max(abs(points.setdefault(tag, xyz[t]) - xyz[t])) < 2e-10
                        )
                    tags = np.array(tags)
                    for axis, side in product(range(3), range(2)):
                        surf = np.take(
                            np.arange(27).reshape(3, 3, 3), 2 * side, axis=axis
                        ).ravel()
                        if tags[surf[0]] > tags[surf[-1]]:
                            surf = surf.reshape(3, 3)[::-1].ravel()
                        signature = tuple(tags[surf])
                        weight = net[surf, 3] / net[surf[0], 3]
                        if signature in seams:
                            sign, other = seams.pop(signature)
                            assert max(abs(other - weight)) < 1e-10
                        else:
                            seams[signature] = (side, weight)
                    corner = j == 1 and l == 1 and v[1] == 1 and w[1] == 1
                    pressure = j == 2 and l == 2 and w[1] == 1
                    pieces.append(
                        (net, tags, xyz, corner, pressure, (sector, j, l, u, v, w))
                    )
    assert digest(path) == before
    X = np.array([points[i] for i in range(len(points))])
    return pieces, X, nodes


def slot(stem, n, grade, along, quarter, local, graded, spacing):
    assert n >= 1 and grade >= 0
    path = stem + ".body.json"
    before = digest(path)
    b = json.load(open(path))
    boss = stem == "boss"
    # Ring topology and full height partitions for the two published templates.
    assert len(b["parents"]) == (8 if boss else 4)
    seq = {}
    period = 0
    for i, p in enumerate(b["parents"]):
        if i == 4:
            period = 0
        seq[p["id"]] = (i // 4, period)
        period += (p["shape"][0] - 1) // p["degrees"][0]
    assert period == (8 if boss else 6)
    links = set()
    for it in b["interfaces"]:
        l, r = it["first"], it["second"]
        assert not any(it["orientation"].values()) and l["axis"] == r["axis"]
        if not l["upper"]:
            l, r = r, l
        assert l["upper"] and not r["upper"]
        if l["axis"] == 0:
            links.add((l["parent"], r["parent"]))
        else:
            assert (
                boss and l["axis"] == 1 and seq[l["parent"]][1] == seq[r["parent"]][1]
            )
            assert r["domain"][1] == [[0, 1], [7, 11]]
    ids = list(seq)
    for i, p in enumerate(ids):
        assert (p, ids[i // 4 * 4 + (i + 1) % 4]) in links
    # The local cuts at contact propagate on regular transverse lines.
    vgr = [cuts(n), cuts(n, grade)] + ([cuts(n, grade, 0)] if boss else [])
    wgr = [cuts(n), cuts(n, grade)] + ([cuts(n, grade, 0)] if boss else [])
    if local:
        assert boss
        vgr[1] = cuts(local, grade)
        wgr[1] = cuts(local, grade)
    if graded:
        assert local and boss and grade == 0
        for grid in (vgr, wgr):
            grid[1:] = [spacing(local), spacing(n, 0)]
    ug = cuts(along or n)
    pieces = []
    points = {}
    nodes = {}
    seams = {}
    for pid, ix, H in spans(b):
        du, dv, dw = np.array(H.shape[:3]) - 1
        lo, k = seq[pid]
        sector = k + ix[0] // du
        if quarter and sector >= 2:
            continue
        j = 2 * lo + ix[1] // dv
        l = ix[2] // dw
        offv = 2 * sum(map(len, vgr[:j]))
        offw = 2 * sum(map(len, wgr[:l]))
        for ii, u in enumerate(ug):
            for jj, v in enumerate(vgr[j]):
                for kk, w in enumerate(wgr[l]):
                    net = np.einsum(
                        "ai,bj,ck,ijkd->abcd",
                        matrix(du, u),
                        matrix(dv, v),
                        matrix(dw, w),
                        H.astype(float),
                        optimize=True,
                    )
                    net = net.reshape(27, 4)
                    assert np.min(net[:, 3]) > 0
                    xyz = net[:, :3] / net[:, 3:]
                    tags = []
                    for t, (a, c, d) in enumerate(product(range(3), repeat=3)):
                        idx = (
                            (2 * (sector * len(ug) + ii) + a) % (2 * period * len(ug)),
                            offv + jj * 2 + c,
                            offw + kk * 2 + d,
                        )
                        tag = nodes.setdefault(idx, len(nodes))
                        tags.append(tag)
                        assert (
                            np.max(abs(points.setdefault(tag, xyz[t]) - xyz[t])) < 2e-10
                        )
                    tags = np.array(tags)
                    for axis, side in product(range(3), range(2)):
                        surf = np.take(
                            np.arange(27).reshape(3, 3, 3), 2 * side, axis=axis
                        ).ravel()
                        signature = tuple(tags[surf])
                        weight = net[surf, 3] / net[surf[0], 3]
                        if signature in seams:
                            sign, other = seams.pop(signature)
                            assert side != sign and max(abs(other - weight)) < 1e-10
                        else:
                            seams[signature] = (side, weight)
                    corner = j == 1 and l == 1 and v[1] == 1 and w[1] == 1
                    pressure = boss and j == 2 and l == 2 and w[1] == 1
                    pieces.append(
                        (net, tags, xyz, corner, pressure, (sector, j, l, u, v, w))
                    )
    assert digest(path) == before
    X = np.array([points[i] for i in range(len(points))])
    return (pieces, X, nodes) if quarter else (pieces, X)


@lru_cache(None)
def contact(R, L, da, db, boss):
    # Exact transverse quotient jet on the last span at a=b=0.
    # x points into the support. z points up. Both transverse axes start at contact.
    if boss:
        assert R == 2 and L == 2
        h = np.array(
            [[[0, 7, 1], [0, 3, 1]], [[0, 5, 1], [1, 3, 1]], [[4, 10, 2], [4, 6, 2]]],
            object,
        )
    else:
        assert R < L
        h = np.array(
            [
                [[2 * R, 2 * R, 2], [0, R, 1], [0, 0, 1]],
                [[L, R, 1], [L, R / 2, 1], [L, 0, 1]],
            ],
            object,
        )
    mat = []
    for deg, step in zip(np.array(h.shape[:2]) - 1, [da, db]):
        m = restrict(int(deg), (F(0), step))
        if deg == 1:
            m = np.stack([m[0], (m[0] + m[1]) / 2, m[1]])
        mat.append(m)
    net = np.kron(*mat) @ h.reshape(-1, 3)
    x = net[:, :2] / net[:, 2, None]
    P = np.array([[1, -2, 1], [0, 2, -2], [0, 0, 1]], object)
    num = np.array(
        [
            np.outer(P[i], P[j]) * net[3 * i + j, 2]
            for i, j in product(range(3), repeat=2)
        ]
    )
    den = num.sum(0)
    jet = {}
    for i, j in ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)):
        jet[i, j] = (
            num[:, i, j]
            - sum(
                den[k, l] * jet[i - k, j - l]
                for k in range(i + 1)
                for l in range(j + 1)
                if k + l
            )
        ) / den[0, 0]
    a = jet[1, 0]
    b = jet[0, 1]
    axis = int(boss)
    q = (a @ x)[axis] / (b @ x)[axis]
    assert all((a - q * b) @ x == 0)
    d = np.stack([2 * jet[2, 0] - q * jet[1, 1], jet[1, 1] - 2 * q * jet[0, 2]])
    T, H = (d @ x).T[:: (-1 if boss else 1)]
    assert H[0] * H[1] > 0
    z = d - np.outer(T, b / (b @ x)[axis])
    C = np.stack([a - q * b, z[0] * H[1] - z[1] * H[0]])
    assert not any(C.sum(1)) and all((C @ x).flat == 0)
    pivots = (3, 4) if boss else (1, 4)
    for i, j in enumerate(pivots):
        assert C[i, j]
        C[i] = C[i] / C[i, j]
        C[1 - i] -= C[i] * C[1 - i, j]
    return C, pivots, net[:, 2] / net[0, 2]


def eliminate(pieces, X, stem, mode, keep_out=False):
    boss = stem == "boss"
    R = F(2) if boss else F(stem.split("-R")[1])
    deps = {}
    rail = set()
    for h, ids, x, corner, _, addr in pieces:
        if not corner:
            continue
        v, w = addr[-2:]
        C, pivots, W = contact(R, R if boss else 2 * R, 1 - v[0], 1 - w[0], boss)
        for line in ids.reshape(3, 3, 3)[:, ::-1, ::-1].reshape(3, 9):
            rail.add(line[0])
            local = X[line]
            assert np.max(abs(C.astype(float) @ local)) < 1e-9
            for row, j in list(zip(C, pivots))[:mode]:
                dep = {k: -a for a, k in zip(row, line) if a and k != line[j]}
                assert deps.setdefault(line[j], dep) == dep
        ww = h[:, 3].reshape(3, 3, 3)[:, ::-1, ::-1].reshape(3, 9)
        assert np.max(abs(ww / ww[:, :1] - W.astype(float))) < 1e-10
    assert len(deps) == len(rail) * mode and all(
        deps.keys().isdisjoint(d) for d in deps.values()
    )
    free = np.flatnonzero(X[:, 2] > 0)
    keep = np.setdiff1d(free, list(deps))
    P = sp.lil_matrix((len(X), len(X)))
    P[keep, keep] = 1
    for i, dep in deps.items():
        for j, v in dep.items():
            P[i, j] = float(v)
    P = P.tocsr()[:, keep]
    affine = np.column_stack([X, np.ones(len(X))])
    assert np.max(abs((P @ affine[keep] - affine)[free])) < 1e-9
    return (
        (sp.kron(P, sp.eye(3)).tocsr(), len(rail), keep)
        if keep_out
        else (sp.kron(P, sp.eye(3)).tocsr(), len(rail))
    )
