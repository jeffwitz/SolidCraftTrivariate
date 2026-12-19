"""Post-selection energy relaxation. Not a recomputed global solution."""

import json
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import brentq
from probes import ARMS, grid, moduli
from maps import distances, label, score
from material_intervals import quad, require, REF
from target import D


def plane(s, lo, hi, indices):
    p, w = quad(np.clip(s.t, lo, hi), 3)

    def gram(k):
        a = s(p, k)
        m = a.T @ (w[:, None] * a)
        return m[np.ix_(indices, indices)]

    return gram(0), gram(1)


def matrix(q, t, s, mat, i, j):
    x, y, z = s
    d = t.physical
    (a, b), (c, e), (_, h) = d.box
    require(z.t[-4] >= h - d.radius, "test below round")
    require(
        np.all(
            (x.t[i + 3] <= a + d.radius)
            | (x.t[i] >= b - d.radius)
            | (y.t[j + 3] <= c + d.radius)
            | (y.t[j] >= e - d.radius)
        ),
        "platen overlap",
    )
    require(
        all(
            np.all(
                (arc.c > d.box[:2, 0] + d.radius) & (arc.c < d.box[:2, 1] - d.radius)
            )
            for arc in d.bore
        ),
        "bore outside platen",
    )
    lam, mu = moduli(mat)
    events = list(np.linspace(0, 1, 5))
    for axis, planes in enumerate((np.r_[x.t - a, b - x.t, y.t - c, e - y.t], z.t)):
        for level in np.unique(planes):

            def f(r):
                point = t.round(r)
                return point[axis] - level * point[-1]

            if f(0) * f(1) < 0:
                events.append(brentq(f, 0, 1))
    K = np.zeros((len(i), len(i)))
    u, w = quad(events, q)
    for point, der, weight in zip(t.round(u), t.round(u, 1), w):
        inset, height = point[:2] / point[-1]
        if height <= z.t[-4]:
            continue
        dz = (der[1] - height * der[2]) / point[2]
        X, U = plane(x, a + inset, b - inset, i)
        Y, V = plane(y, c + inset, e - inset, j)
        K += (
            weight
            * dz
            * (
                mu * (X * V + U * Y) * z(height)[-1] ** 2
                + (lam + 2 * mu) * X * Y * z(height, 1)[-1] ** 2
            )
        )
    return K


def relax(K, r):
    scale = 1 / np.sqrt(np.diag(K))
    factor = cho_factor(K * np.outer(scale, scale))
    shift = scale[:, None] * cho_solve(factor, -r * scale[:, None])
    res = np.linalg.norm(K @ shift + r, axis=0) / np.linalg.norm(r, axis=0)
    change = -(shift * r).sum(axis=0) / abs(D)
    return change, res


def main():
    _, mat, t, _, s = grid()
    root = REF.parent
    previous = json.loads(
        (root / "cartesian-band-control/comparison.json").read_text()
    )["solves"]
    refs = [
        abs(json.loads((root / folder / "platen-fem.json").read_text())["reaction"])
        for folder in ("cartesian-band-control", "dirichlet-crossing")
    ]
    mask = label(distances(t.physical, s), 2) == 0
    shape = tuple(len(s[k].c) for k in (0, 2, 1))
    last = np.indices(shape)[1].ravel() == shape[1] - 1
    report = {}
    for q in (9, 6):
        values, valid = score(s, q)
        selected = mask & last & valid[:, 2]
        require(selected.sum() == 492, "wrong probe count")
        i, _, j = np.unravel_index(np.flatnonzero(selected), shape)
        K = matrix(q, t, s, mat, i, j)
        src = np.load(f"global{q}.npz")
        mismatch = np.max(abs(K.diagonal() / src["energy"][selected, 2] - 1))
        r = src["work"][selected, 2, :]
        for arm in ARMS[1:]:
            require(
                not np.load(f"local-{arm}{q}.npy").reshape(-1, 3)[selected].any(),
                "unexpected collar at top",
            )
        drop, res = relax(K, r)
        record = dict(diag_error=mismatch, rows=int(selected.sum()))
        for k, arm in enumerate(ARMS):
            R = abs(previous[f"{arm}Yq{q}"]["reaction"])
            total = values[:, :, k].sum()
            record[arm] = dict(
                reduction_N=drop[k],
                residual=res[k],
                fractions=[drop[k] / (R - ref) for ref in refs],
                last_share=values[selected, 2, k].sum() / total,
                lower_share=values[mask & ~last, 2, k].sum() / total,
                tangent_share=values[mask, :2, k].sum() / total,
            )
        print(q, record, flush=True)
        report[str(q)] = record
    change = max(
        abs(report["6"][a]["reduction_N"] / report["9"][a]["reduction_N"] - 1)
        for a in ARMS
    )
    ok = change < 0.01 and all(
        row["diag_error"] <= 1e-5
        and all(row[a]["residual"] < 1e-8 and row[a]["reduction_N"] > 0 for a in ARMS)
        for row in report.values()
    )
    half = all(row[a]["fractions"][1] >= 0.5 for row in report.values() for a in ARMS)
    report.update(max_change=change, checks=bool(ok), half_gate=bool(ok and half))
    Path("restricted.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
