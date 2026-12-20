"""One-sided actual solutions on all common faces; evaluate all loads jointly."""

from pathlib import Path
import sys
import json
from collections import defaultdict
import numpy as np
from axial import Body, Trial
from axial_solve import surface
from maps import constitutive, LAM, MU


def diagnostics(g, n):
    # g: side, quadrature, solution, component, derivative. W is energy
    # density; J uses differences *before* the quadratic form, not [W].
    eps = 0.5 * (g + g.swapaxes(-1, -2))
    sigma = constitutive(g)
    W = 0.5 * (eps * sigma).sum((-2, -1))
    d = eps[0] - eps[1]
    t = sigma[0] - sigma[1]
    dg = g[0] - g[1]
    jump = 0.5 * (d * t).sum((-2, -1))
    a = (dg @ n[:, None, :, None])[..., 0]
    tr = (t @ n[:, None, :, None])[..., 0]
    normal = (tr * n[:, None, :]).sum(-1)
    shear = tr - normal[:, :, None] * n[:, None, :]
    compare = 0.5 * (normal**2 / (2 * MU + LAM) + (shear * shear).sum(-1) / MU)
    error = max(
        abs(dg - a[:, :, :, None] * n[:, None, None, :]).max(),
        abs(jump - compare).max(),
        abs(jump - 0.5 * (tr * a).sum(-1)).max(),
    )
    if np.min(jump) < 0 or not error < 1e-8:
        raise ArithmeticError("normal or energy identity")
    return np.stack(
        [(d * d).sum((-2, -1)), (tr * tr).sum(-1), (W[0] - W[1]) ** 2, jump], axis=2
    ), error


def jumps(root, key, factory=Trial, kinds=("0", "b", "1")):
    body = Body(key)
    m = body.m
    trial = [factory(body, k) for k in kinds]
    if not trial[-1].smooth:
        raise ValueError("last trial must be smooth")
    tags = [s.key + load + "6" for s in trial for load in "PU"]
    sol = [
        np.column_stack([np.load(root / (t + ".npz"))["u"] for t in tags[i : i + 2]])
        for i in range(0, len(tags), 2)
    ]
    out = defaultdict(list)
    err = gap = jet = 0.0
    for tag, pair in zip(body.faces, m.internal, strict=True):
        values = []
        grads = []
        pieces = []
        for c, _, p in pair:
            h = []
            k = []
            tables = []
            for i, s in enumerate(trial):
                if i == 0 or c.affected:
                    x, w, u, g, n = surface(s, c, p, 5)
                tables.append((u, g, s.cols(c)))
                data = sol[i][s.cols(c)]
                h.append(u @ data)
                k.append(data.T @ g)
            pieces.append((x, w, n, tables))
            values.append(np.hstack(h).reshape(len(x), len(tags), 3))
            grads.append(np.concatenate(k, axis=1).reshape(len(x), len(tags), 3, 3))
        x, w, n, *_ = pieces[0]
        if (
            max(
                abs(x - pieces[1][0]).max(),
                abs(w - pieces[1][1]).max(),
                abs(n - pieces[1][2]).max(),
            )
            > 1e-8
        ):
            raise ValueError("map or orientation")
        for j in range(len(trial)):
            cols = np.union1d(*(p[-1][j][2] for p in pieces))
            d0 = np.zeros((len(x), len(cols)))
            d1 = np.zeros((*d0.shape, 3))
            for i, p in enumerate(pieces):
                b, g, idx = p[-1][j]
                ix = np.searchsorted(cols, idx)
                d0[:, ix] += (1 - 2 * i) * b
                if tag == "axial" and trial[j].smooth:
                    d1[:, ix] += (1 - 2 * i) * g
            gap = max(gap, abs(d0).max())
            jet = max(jet, abs(d1).max())
        terms, e = diagnostics(np.stack(grads), n)
        err = max(err, e)
        peak = terms[:, :, 1].argmax(0)
        out[tag].append(
            (
                float(w.sum()),
                (w[:, None, None] * terms).sum(0),
                np.linalg.norm(values[0] - values[1], axis=2).max(0),
                terms[:, :, 1].max(0),
                x[peak],
            )
        )
    if max(jet, gap) > 1e-8:
        raise ValueError(("basis readback", jet, gap))
    report = {k: {} for k in tags}
    for tag, group in out.items():
        area, total, dis, peak, where = map(np.array, zip(*group))
        a = float(area.sum())
        avg = total.sum(0) / a
        for k, t in enumerate(tags):
            i = peak[:, k].argmax()
            r = np.sqrt(avg[k, :3])
            report[t][tag] = dict(
                faces=len(group),
                area_mm2=a,
                strain_rms=r[0],
                traction_rms_mpa=r[1],
                W_jump_rms_mpa=r[2],
                J_mean_mpa=avg[k, 3],
                gap_mm=dis[:, k].max(),
                peak_mpa=np.sqrt(peak[i, k]),
                peak_xyz=where[i, k].tolist(),
            )
    report["audit"] = dict(
        max_identity=err, trace_columns=gap, selected_grad_columns=jet
    )
    print(report["audit"])
    (root / (key + "-jumps.json")).write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    for t in tags:
        print(
            t,
            [
                report[t][k]["traction_rms_mpa"]
                for k in ("axial", "lateral", "mantle", "remaining")
            ],
        )


if __name__ == "__main__":
    jumps(Path(sys.argv[1]), sys.argv[2])
