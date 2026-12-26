"""Paired cubic solves and replay of the archived raw probes."""

from pathlib import Path
import numpy as np
import json, time, sys
from cubic import assemble_grid, prolong, stiffness
from loaded import factor
from mesh import digest


def stem(label, m, q=6, mult=1):
    return f"{label}-p3-{m}-{q}-c{3 - mult}"


def solve(label, m, q=6, mult=1):
    case = "step" if label == "vary" else label
    name = stem(label, m, q, mult)
    start = time.monotonic()

    def source():
        return [digest(case + s) for s in (".body.json", ".step")]

    before = source()
    old = json.loads(Path(label + "-20-6-strip.json").read_text())
    assert old["source"] == before
    e, X, nodes, deps, a = assemble_grid(case, m, mult)
    P, fixed = prolong(case, X, nodes, deps, a)
    K, f, vol = stiffness(e, X, q, label == "vary")
    A = (P.T @ K @ P).tocsr()
    b = P.T @ f
    t = time.monotonic()
    y, cond = factor(A, b)
    elapsed = time.monotonic() - t
    U = (P @ y).reshape(X.shape)
    residual = np.linalg.norm(A @ y - b) / np.linalg.norm(b)
    F = f.reshape(X.shape)
    react = np.where(fixed, (K @ U.ravel() - f).reshape(X.shape), 0)
    full = 1 if case == "step" else 4
    balance = (react + F).sum(0)
    moment = np.cross(X, react + F).sum(0)
    if case == "boss":
        # Sum the four rotated copies. Periodic cut reactions cancel in pairs.
        for u, j, k in nodes:
            if u == 2 * a:
                assert (
                    abs(
                        U[nodes[u, j, k]] - U[nodes[0, j, k]][[1, 0, 2]] * [-1, 1, 1]
                    ).max()
                    < 1e-10
                )
        balance, moment = balance * [0, 0, 4], moment * [0, 0, 4]
    force = full * F[:, 2].sum()
    print(name, len(y), residual, force, vol * full, balance, moment, flush=True)
    assert abs(balance).max() < 1e-6 and abs(moment).max() < 1e-5
    assert (
        abs(force - old["force"]) < 1e-5 and abs(full * vol / old["volume"] - 1) < 1e-7
    )
    if label == "vary":
        assert abs(np.cross(X, F).sum(0)[0] + 250 - 200 / np.pi**2) < 1e-5
    assert residual < 1e-8 and before == source()
    cfg = dict(
        case=case,
        load=label,
        source=before,
        local=m,
        q=q,
        mult=mult,
        cells=len(e),
        free=len(y),
        nnz=A.nnz,
        scalar_rows=len(deps),
        force=force,
        volume=full * vol,
        energy=full * (f @ U.ravel()) / 2,
        balance=balance.tolist(),
        moment=moment.tolist(),
        scaled_condition_estimate=cond,
        residual=residual,
        factor_and_condition_s=elapsed,
        seconds=time.monotonic() - start,
    )
    np.savez_compressed(name + ".npz", X=X, U=U)
    Path(name + ".json").write_text(json.dumps(cfg, indent=2))
    print(cfg, flush=True)


if __name__ == "__main__":
    for job in sys.argv[1:]:
        c, *args = job.split(":")
        solve(c, *map(int, args))
