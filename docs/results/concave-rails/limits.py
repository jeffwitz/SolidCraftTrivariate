"""Evaluate smooth rail limits from derivatives, never invert a singular Jacobian."""

import json, sys
import numpy as np
from pathlib import Path
from study import sig, evaluate
from recipe import build, distribution
from fem import Reference


def strip(H, X, U, t):
    # Combine the position and displacement with their common denominator.
    W = H[:, 3]
    A = np.column_stack([X, U, np.ones(27)]) * W[:, None]
    A = A.reshape(3, 3, 3, 7)[:, ::-1, ::-1]
    B = np.array([(1 - t) ** 2, 2 * t * (1 - t), t * t])
    G = np.array([-2 * (1 - t), 2 - 4 * t, 2 * t])
    a = np.einsum("i,ijkl->jkl", B, A)
    h = a[0, 0]
    d0 = G @ A[:, 0, 0]
    da = 2 * (a[1, 0] - h)
    db = 2 * (a[0, 1] - h)
    daa = 2 * (a[2, 0] - 2 * a[1, 0] + h)
    dbb = 2 * (a[0, 2] - 2 * a[0, 1] + h)
    dab = 4 * (a[1, 1] - a[1, 0] - a[0, 1] + h)

    def first(d):
        return (d[:-1] - d[-1] * h[:-1] / h[-1]) / h[-1]

    def second(d, l, r):
        return first(d) - (l[-1] * first(r) + r[-1] * first(l)) / h[-1]

    u, x, y = map(first, [d0, da, db])
    q = x[2] / y[2]
    assert abs(x - q * y).max() < 2.0e-11
    ab = second(dab, da, db)
    vals = []
    for normal in (second(daa, da, da) - q * ab, ab - q * second(dbb, db, db)):
        jets = np.stack([u, y, normal])
        grad = np.linalg.solve(jets[:, :3], jets[:, 3:]).T
        vals.append(sig(grad[None])[0])
    return vals


def limits(prefix):
    cfg = json.loads(Path(prefix + ".json").read_text())
    case = cfg["case"]
    pocket = case in ("boss", "pocket")
    parts, X, _ = build(
        case,
        cfg["n"],
        0,
        cfg["along"],
        True,
        cfg["local"],
        True,
        distribution(cfg.get("trial", False)),
    )
    solution = np.load(prefix + ".npz")
    assert np.max(abs(solution["X"] - X)) < 1e-11
    U = solution["U"]
    assert len(X) == len(U)
    traces = {}
    for H, ids, x, corner, _, (i, j, k, u, v, w) in parts:
        side = (
            j == 2 and v[0] == 0 and ((k == 1 and w[1] == 1) or (k == 2 and w[0] == 0))
        )
        if not (corner or side):
            continue
        for t in np.linspace(0, 1, 13):
            out = traces.setdefault((i, u, t), {})
            if corner:
                out["strip"] = strip(H, x, U[ids], t)
            else:
                P, _, S = evaluate(
                    H,
                    x,
                    np.array([t]),
                    np.array([0.0]),
                    np.array([float(k == 1)]),
                    U[ids],
                )
                out[k] = S[0]
                out["xyz"] = P[0]
    assert len(traces) == 2 * cfg["along"] * 13
    d = json.loads(Path(prefix + ".report.json").read_text())
    pk = max(abs(k["reference"]["signed_MPa"]) for k in d["components"].values())
    # Independent one-sided T6 field in the last element. Diagnostic only.
    _, T = Reference(0.0125, case)(np.array([[10.0, 7.0]]))
    xx, zz, yy, xz = T[0]
    ref = np.array([[xx, 0, xz], [0, yy, 0], [xz, 0, zz]])
    if prefix.startswith("vary"):
        from fourier import fields, reconstruct

        mode = fields(0.0125, np.array([[10.0, 7.0]]))
    err = []
    gap = []
    spread = []
    for o in traces.values():
        x, y, _ = o["xyz"]
        R = np.array([[x, -y, 0], [y, x, 0], [0, 0, 10]]) / 10 if pocket else np.eye(3)
        if prefix.startswith("vary"):
            _, extra = reconstruct(
                (np.zeros((1, 3)), np.zeros((1, 3, 3))),
                mode,
                np.array([0]),
                np.array([y]),
            )
            target = ref + extra[0][[0, 2, 1]][:, [0, 2, 1]]
        else:
            target = R @ ref @ R.T
        a, b = o["strip"]
        spread.append(abs(a - b).max())
        S = np.stack([a, o[1], o[2]])
        gap.append(np.ptp(S, 0).max())
        err.append(abs(S - target).max())
    worst = next(v for j, v in enumerate(traces.values()) if j == np.argmax(gap))
    results = dict(
        stations=len(traces),
        within_strip_pct=100 * max(spread) / pk,
        across_pieces_pct=100 * max(gap) / pk,
        versus_fem_contact_pct=100 * max(err) / pk,
        worst_jump_xyz=worst["xyz"].tolist(),
    )
    print(prefix, results, flush=True)
    Path(prefix + ".limits.json").write_text(json.dumps(results, indent=2))


if __name__ == "__main__":
    for name in sys.argv[1:]:
        limits(name)
