"""Read selected weak rows by physical gradients, not mixed moment matrices."""

import json
from pathlib import Path
import sys
import numpy as np
from bands import Band
from carriers import Cartesian
from probes import grid, ARMS
from ladder import greville
from material_intervals import quad
from wall_cut import cut_rule
from read_field import band_values, stress


def points(D, s, trial, index):
    # Expand only nonzero test-support intersections, with four Gauss points
    # on the knot union instead of the mixed primitive's three.
    data = D.copy()
    for i, k in enumerate(index):
        a, b = s[i].t[[k, k + 3]]
        cols = slice(1 + 2 * i, 3 + 2 * i)
        lo, hi = data[:, cols].T
        keep = (hi >= a) & (lo <= b)
        data = data[keep]
        data[:, cols] = np.clip(data[:, cols], a, b)
        if a != s[i].t[0]:
            data = data[data[:, 2 + 2 * i] > a]
        if b != s[i].t[-1]:
            data = data[data[:, 1 + 2 * i] < b]
    for i, k in enumerate(index):
        cols = slice(1 + 2 * i, 3 + 2 * i)
        pieces = []
        line, inv = np.unique(data[:, cols], axis=0, return_inverse=True)
        single = line[:, 0] == line[:, 1]
        pieces.append(data[single[inv]])
        for h in np.flatnonzero(~single):
            a, b = line[h]
            knots = np.union1d(s[i].t, trial[i].t)
            x, w = quad(np.r_[a, b, knots[(knots > a) & (knots < b)]], 4)
            rows = data[inv == h]
            copy = np.repeat(rows, len(x), axis=0)
            copy[:, cols] = np.tile(x, len(rows))[:, None]
            copy[:, 0] *= np.tile(w, len(rows))
            pieces.append(copy)
        data = np.vstack(pieces)
    return data[:, 1::2], data[:, 0]


def gradient(s, index, p):
    v = np.stack([a(x)[:, k] for a, k, x in zip(s, index, p.T)])
    g = np.stack([a(x, 1)[:, k] for a, k, x in zip(s, index, p.T)])
    return (g * np.roll(v, 1, axis=0) * np.roll(v, -1, axis=0)).T


def direct_volume(s, stage, index, D, net, mat):
    p, w = points(D, s, stage[0], index)
    grad = gradient(s, index, p)
    test = np.eye(3)[None, :, :, None] * grad[:, None, None, :]
    sigma = stress(test.reshape(-1, 3, 3), mat).reshape(test.shape)
    diagonal = np.einsum("piab,piab,p->i", sigma, test, w)
    load = np.zeros((3, 3))
    for start in range(0, len(w), 2048):
        sl = slice(start, start + 2048)
        # Only 27 active tensor splines at any point.
        cols = []
        for a, x in zip(stage[0], p[sl].T):
            i = np.clip(a.t.searchsorted(x, side="right") - 3, 0, len(a.c) - 3)
            cols.append(i[:, None] + np.arange(3))
        V = net[
            cols[0][:, :, None, None],
            cols[1][:, None, :, None],
            cols[2][:, None, None, :],
        ]
        for k in range(3):
            factors = [
                np.take_along_axis(a(x, int(k == i)), ids, 1)
                for i, (a, x, ids) in enumerate(zip(stage[0], p[sl].T, cols))
            ]
            dv = np.einsum("pi,pj,pk,pijkca->pca", *factors, V, optimize=True)
            load += np.einsum("pic,pca,p->ia", sigma[sl, :, :, k], dv, w[sl])
    return diagonal, load


def local(s, index, b, control, t, q, mat):
    uv, w = cut_rule(b, q, t)
    # Cull in XZ before expanding depth quadrature.
    a, c = index[0], index[2]
    chunks = []
    for start in range(0, len(w), 2048):
        x, z = b.plane(*uv[start : start + 2048].T, geom=True)[0].T
        mask = (
            (x > s[0].t[a])
            & (x < s[0].t[a + 3])
            & (z > s[2].t[c])
            & (z < s[2].t[c + 3])
        )
        chunks.extend(start + np.flatnonzero(mask))
    y = s[1]
    lo, hi = y.t[[index[1], index[1] + 3]]
    knots = np.r_[y.t, b.y0 + (b.y1 - b.y0) * b.y.t]
    ys, dy = quad(np.clip(knots, max(b.y0, lo), min(b.y1, hi)), 4)
    out = np.zeros(3)
    for h in range(0, len(chunks), 512):
        ids = chunks[h : h + 512]
        _, J = b.plane(*uv[ids].T, geom=True)
        area = w[ids] * (J[:, 0, 1] * J[:, 1, 0] - J[:, 0, 0] * J[:, 1, 1])
        assert np.all(area > 0)
        for Y, v in zip(ys, dy):
            pts = np.c_[uv[ids], np.full(len(ids), Y)]
            pos, _, g = band_values(b, control, pts)
            out += np.einsum(
                "pij,pj,p->i", stress(g, mat), gradient(s, index, pos), area * v
            )
    return out


def main(q):
    d, mat, t, stage, s = grid()
    D = np.load(f"D{q}.npy")
    trial, E, *_ = stage
    nx, ny, nz = [len(a.c) for a in trial]
    bulk = ny * E.shape[1]
    full = [np.load(f"{a}Yq{q}.npy").reshape(-1, 3) for a in ARMS]
    net = np.stack(
        [
            (E @ u[:bulk].reshape(E.shape[1], -1))
            .reshape(nx, nz, ny, 3)
            .transpose(0, 2, 1, 3)
            for u in full
        ],
        axis=-1,
    )
    top = d.box[2, 1]
    x = d.box[0, 0]
    sites = [
        [x + d.radius, 20, top - 0.5],
        [x + 0.5, 20, 0.5],
        [d.box[0, 1] - 0.5, 20, top],
    ]
    for clear in (False, True):
        a, c = Band(d, clear).plane(np.array([0.32]), np.array([0.19]), geom=True)[0][0]
        sites.append([a, 10, c])
    rows = []
    for i, p in enumerate(sites):
        idx = [int(np.argmin(abs(greville(a) - v))) for a, v in zip(s, p)]
        row = (idx[0] * len(s[2].c) + idx[2]) * len(s[1].c) + idx[1]
        diag, load = direct_volume(s, stage, idx, D, net, mat)
        if i >= 3:
            for k, kind in enumerate((Cartesian, Band), 1):
                b = kind(d, i == 4)
                start = bulk + (kind(d, False).n if i == 4 else 0)
                coef = full[k][start : start + b.n].reshape(-1, b.shape[-1], 3)
                load[:, k] += local(s, idx, b, coef, t, q, mat)
        rows.append(dict(row=row, diag=diag.tolist(), work=load.tolist()))
        print(q, idx, diag, load, flush=True)
    Path(f"direct{q}.json").write_text(json.dumps(rows))


if __name__ == "__main__":
    for order in sys.argv[1:]:
        main(int(order))
