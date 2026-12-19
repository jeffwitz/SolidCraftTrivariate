"""Read raw probe fields after solving. No traction stresses as platen oracle."""

from pathlib import Path
import json
import numpy as np
import check
from run import require
from material_intervals import REF, inputs, axes
from read_field import Band, inverse, band_values, stress
from target import P5, D


def preload(d, p):
    p = (p.reshape(-1, 3) - d.origin) @ d.axes.T
    s = list(axes(d))
    dims = tuple(len(a.c) for a in s)
    factors = [(a(x), a(x, 1)) for a, x in zip(s, p.T)]
    bands = []
    for clear in (False, True):
        b = Band(d, clear)
        ids = np.flatnonzero(
            (p[:, 1] > b.y0)
            & (p[:, 1] < b.y1)
            & (p[:, 0] >= b.net[:, 0].min())
            & (p[:, 0] <= b.net[:, 0].max())
        )
        uv, ok = inverse(b, p[ids][:, [0, 2]])
        ids = ids[ok]
        bands.append((b, ids, np.c_[uv[ok], p[ids, 1]]))
    return dims, factors, bands


def evaluate(tag, mat, dims, factors, bands):
    v = np.load(tag + ".npy").reshape(-1, 3)
    n = np.prod(dims)
    net = v[:n].reshape(*dims, 3)
    v = v[n:]
    grad = []
    for k in range(3):
        x, y, z = [pair[int(i == k)] for i, pair in enumerate(factors)]
        # Explicit contraction order avoids dense station x tensor basis.
        tmp = x @ net.reshape(dims[0], -1)
        tmp = np.einsum("pi,pij->pj", y, tmp.reshape(len(y), dims[1], -1))
        grad.append(np.einsum("pi,pij->pj", z, tmp.reshape(len(z), -1, 3)))
    G = np.stack(grad, axis=-1)
    if len(v):
        for b, ids, t in bands:
            coeff = v[: b.n].reshape(-1, b.shape[-1], 3)
            v = v[b.n :]
            G[ids] += band_values(b, coeff, t)[-1]
    assert not len(v) and np.isfinite(G).all()
    return stress(G, mat).reshape(2, 2, -1, 3, 3)


def main():
    require(
        REF / "stresses.npz",
        "eacd156572c59e0be551caa54cb59668228a3c297a8b53a96ffdb6745264bcc5",
    )
    old = np.load(REF / "stresses.npz")
    x = old["xyz"]
    d, j = inputs()
    setup = preload(d, x)
    fem = json.loads(Path("platen-fem.json").read_text())
    assert max(fem["trace"], fem["residual"], fem["balance"]) < 1e-8
    fields = {"Uref": np.load("platen-stress.npy")}
    sol = {}
    results = {}
    for q in (6, 9):
        sol.update(json.loads(Path(f"solve{q}.json").read_text()))
    source = REF.parent / "sketch-offset-crossing"
    pressure = np.load(source / "stresses.npz")
    for kind in ["M", "U"]:
        truth = old["P5"] if kind == "M" else fields["Uref"]
        ref = dict(energy=P5["energy"], reaction=-P5["area"]) if kind == "M" else fem
        for arm in ["bulk", "offset"]:
            pair = kind + arm
            for q in ("6", "9"):
                tag = pair + q
                r = sol[tag]
                u = fields[tag] = evaluate(tag, j["material"], *setup)
                if kind == "M":
                    np.testing.assert_allclose(
                        u * r["old_mean"] / D, pressure[arm + q], atol=2e-8, rtol=0
                    )
                rows = [
                    check.score(x[i, k], u[i, k], truth[i, k], k)
                    for i, k in np.ndindex(2, 2)
                ]
                delta = {
                    key + "_error": abs(r[key] / ref[key] - 1)
                    for key in ("energy", "reaction")
                }
                passes = (
                    max(delta.values()) <= 0.01
                    and max(r[k] for k in ("residual", "balance", "base_imbalance"))
                    < 1e-8
                    and r["trace"] < 1e-9
                )
                results[tag] = dict(
                    **r,
                    **delta,
                    base_pass=bool(passes),
                    profiles=rows,
                    profiles_pass=all(v["passed"] for v in rows),
                )
                print(
                    tag,
                    delta,
                    passes,
                    [
                        (v["vm"], v["peak"], v["ref"], v["motion"], v["passed"])
                        for v in rows
                    ],
                    flush=True,
                )
            lo, hi = pair + "6", pair + "9"
            results[pair] = check.sensitivity(
                fields[lo], fields[hi], sol[lo]["energy"], sol[hi]["energy"]
            )
    Path("metrics.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
    np.savez_compressed("stresses.npz", **fields)


if __name__ == "__main__":
    main()
