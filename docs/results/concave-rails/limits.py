"""Evaluate smooth rail limits from derivatives, never invert a singular Jacobian."""

import json, sys
import numpy as np
from pathlib import Path
from study import sig, evaluate, grid, element_controls
from mesh import bern
from fem import Reference


def strip(H, X, U, t):
    # Combine the position and displacement with their common denominator.
    W = H[:, 3]
    p = 3 if len(H) == 64 else 2
    A = np.column_stack([X, U, np.ones(len(H))]) * W[:, None]
    A = A.reshape(p + 1, p + 1, p + 1, 7)[:, ::-1, ::-1]
    B = bern(np.array([t]), p)[0]
    prev = bern(np.array([t]), p - 1)[0]
    G = p * (np.r_[0, prev] - np.r_[prev, 0])
    a = np.einsum("i,ijkl->jkl", B, A)
    h = a[0, 0]
    d0 = G @ A[:, 0, 0]
    da = p * (a[1, 0] - h)
    db = p * (a[0, 1] - h)
    daa = p * (p - 1) * (a[2, 0] - 2 * a[1, 0] + h)
    dbb = p * (p - 1) * (a[0, 2] - 2 * a[0, 1] + h)
    dab = p * p * (a[1, 1] - a[1, 0] - a[0, 1] + h)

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
    parts, X = grid(cfg)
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
        x, field = element_controls(H, x, U[ids])
        for t in np.linspace(0, 1, 7 if side and "transfer" in cfg else 13):
            key = (
                (i, round(24 * (float(u[0]) + t * float(u[1] - u[0]))))
                if "transfer" in cfg
                else (i, u, t)
            )
            out = traces.setdefault(key, {})
            if corner:
                out["strip"] = strip(H, x, field, t)
            else:
                P, _, S = evaluate(
                    H,
                    x,
                    np.array([t]),
                    np.array([0.0]),
                    np.array([float(k == 1)]),
                    field,
                )
                out[k] = S[0]
                out["xyz"] = P[0]
    assert len(traces) == (50 if "transfer" in cfg else 2 * cfg.get("along", 2) * 13)
    d = json.loads(Path(prefix + ".report.json").read_text())
    pk = max(abs(k["reference"]["signed_MPa"]) for k in d["components"].values())
    # Independent one-sided T6 field in the last element. Diagnostic only.
    if case != "end" and not prefix.startswith("transfer-boss"):
        _, T = Reference(0.0125, case)(np.array([[10.0, 7.0]]))
        xx, zz, yy, xz = T[0]
        ref = np.array([[xx, 0, xz], [0, yy, 0], [xz, 0, zz]])
    if prefix.startswith(("vary", "transfer-step")):
        from fourier import fields, reconstruct

        mode = fields(0.0125, np.array([[10.0, 7.0]]))
    if prefix.startswith("transfer-boss"):
        import side

        lateral = side.fields(0.0125, np.array([[10.0, 7.0]]))
    if case == "end":
        from end_tet import generate, locate

        refdata = np.load("end-fem-0.5-field.npz")
        x, t, _, lookup = generate(0.5)
        assert np.array_equal(x, refdata["X"]) and np.array_equal(t, refdata["T"])
        _, end, inside, _ = locate(
            np.array([o["xyz"] for o in traces.values()]), lookup, x, refdata["U"], t
        )
        import gmsh

        gmsh.finalize()
    err = []
    gap = []
    spread = []
    for j, o in enumerate(traces.values()):
        x, y, _ = o["xyz"]
        R = np.array([[x, -y, 0], [y, x, 0], [0, 0, 10]]) / 10 if pocket else np.eye(3)
        if prefix.startswith(("vary", "transfer-step")):
            _, extra = reconstruct(
                (np.zeros((1, 3)), np.zeros((1, 3, 3))),
                mode,
                np.array([0]),
                np.array([y]),
            )
            target = ref + extra[0][[0, 2, 1]][:, [0, 2, 1]]
        elif prefix.startswith("transfer-boss"):
            _, extra = side.reconstruct(lateral, np.array([0]), o["xyz"][None])
            target = R @ extra[0][[0, 2, 1]][:, [0, 2, 1]] @ R.T
        elif case == "end":
            target = end[j]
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
    if case == "end":
        results["outside"] = int(sum(~inside))
        results["at_end_pct"] = (
            100
            * max(v for v, o in zip(err, traces.values()) if o["xyz"][1] > 10 - 1e-8)
            / pk
        )
    print(prefix, results, flush=True)
    Path(prefix + ".limits.json").write_text(json.dumps(results, indent=2))


if __name__ == "__main__":
    for name in sys.argv[1:]:
        limits(name)
