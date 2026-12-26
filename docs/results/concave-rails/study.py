"""Coupled 3D assembly on global tensor refinements. External experiment."""

from recipe import build, eliminate
from mesh import digest
import numpy as np, scipy.sparse as sp, json
from pathlib import Path
from mesh import rule, quadrature
from slot_field import sig, exact, local, lam, mu
from cvxopt import cholmod, matrix, spmatrix
import time, sys


def vm(S):
    return np.sqrt(
        1.5
        * (
            (S - np.trace(S, axis1=-2, axis2=-1)[:, None, None] * np.eye(3) / 3) ** 2
        ).sum((1, 2))
    )


def evaluate(h, xyz, u, v, w, U):
    n = 4 if len(h) == 64 else 3
    N, D = local(h.reshape(n, n, n, 4), u, v, w)
    G = D @ np.linalg.inv(xyz.T @ D)
    return N @ xyz, N @ U, sig(U.T @ G)


def setup(pieces, X, q, boss):
    rhs = np.zeros_like(X)
    data = []
    volume = 0.0
    K = sp.csr_matrix((X.size, X.size))
    for num, (h, ids, x, corner, pressure, _) in enumerate(pieces):
        H = h.reshape(3, 3, 3, 4)
        G, w = quadrature(H, q, corner=corner)
        volume += w.sum()
        D = G.transpose(2, 1, 0).reshape(81, -1)
        T = ((D * w) @ D.T).reshape(3, 27, 3, 27)
        ke = (
            lam * T
            + mu * T.transpose(2, 1, 0, 3)
            + np.eye(3)[:, None, :, None]
            * (mu * sum(T[i, :, i, :] for i in range(3)))[None, :, None, :]
        )
        idx = (3 * ids[None, :] + np.arange(3)[:, None]).ravel().astype(np.int32)
        data.append((idx.repeat(81), np.tile(idx, 81), ke.ravel()))
        if len(data) >= 384 or num == len(pieces) - 1:
            i, j, v = map(np.concatenate, zip(*data))
            K += sp.coo_matrix((v, (i, j)), shape=K.shape).tocsr()
            data = []
        if boss:
            if pressure:
                N, ds = quadrature(H, q, (2, 1))
                rhs[ids] -= N.T @ ds
        else:
            B = rule((3, 3, 3), q, None, corner)[1] * h[:, 3]
            S = exact((B / B.sum(1)[:, None]) @ x)
            rhs[ids] += np.einsum("q,qnj,qij->ni", w, G, S)
    return K, rhs.ravel(), volume


def check_field(pieces, U, q):
    pk = vp = num = den = 0.0
    for h, ids, x, corner, _, addr in pieces:
        G, w = quadrature(h.reshape(3, 3, 3, 4), q, corner=corner)
        B = rule((3, 3, 3), q, None, corner)[1] * h[:, 3]
        S = exact((B / B.sum(1)[:, None]) @ x)
        pk = max(pk, abs(S).max())
        vp = max(vp, vm(S).max())
        num += w @ ((sig(U[ids].T @ G) - S) ** 2).sum((1, 2))
        den += w @ (S**2).sum((1, 2))
    near = {}
    for d in (0.0001, 0.000001):
        err = eq = 0.0
        for h, ids, x, corner, _, _ in pieces:
            if not corner:
                continue
            u = np.repeat([0.1, 0.5, 0.9], 21)
            v = np.tile(np.linspace(0, 1, 21), 3)
            xyz, _, S = evaluate(h, x, u, 1 - d * v, 1 - d * (1 - v), U[ids])
            T = exact(xyz)
            err = max(err, abs(S - T).max())
            eq = max(eq, abs(vm(S) - vm(T)).max())
        near[d] = [100 * err / pk, 100 * eq / vp]
    return dict(L2_pct=100 * np.sqrt(num / den), near_pct=near)


def linear(A, b):
    A = sp.tril(A, format="coo")
    y = matrix(b)
    cholmod.linsolve(spmatrix(A.data, A.row, A.col, size=A.shape), y)
    return np.asarray(y).ravel()


def run(stem, n, grade, along, q, modes):
    before = [digest(stem + s) for s in [".step", ".body.json"]]
    start = time.time()
    pieces, X = build(stem, n, grade, along)
    boss = stem == "boss"
    K, f, vol = setup(pieces, X, q, boss)
    for mode in modes:
        P, N = eliminate(pieces, X, stem, mode)
        A = (P.T @ K @ P).tocsr()
        b = P.T @ f
        y = linear(A, b)
        x = P @ y
        res = np.linalg.norm(A @ y - b) / np.linalg.norm(b)
        assert res < 1e-8
        U = x.reshape(-1, 3)
        result = dict(
            part=stem,
            n=n,
            grade=grade,
            along=along,
            q=q,
            cells=len(pieces),
            mode=mode,
            nodes=N,
            rank=N * mode,
            unknowns=len(y),
            residual=res,
            energy=f @ x / 2,
            volume=vol,
        )
        prefix = f"{stem}-{n}-{grade}-{along}-{q}-{mode}"
        if boss:
            support = (K @ x - f).reshape(-1, 3)[X[:, 2] == 0]
            force = f.reshape(-1, 3).sum(0)
            result.update(force=force.tolist(), reaction=support.sum(0).tolist())
            assert (
                abs(force[2] + 75 * np.pi) < 1e-3
                and abs(force + support.sum(0)).max() < 1.0e-6
            )
        else:
            result.update(check_field(pieces, U, q))
        assert before == [digest(stem + s) for s in [".step", ".body.json"]]
        result.update(source=before, seconds=round(time.time() - start, 2))
        np.savez_compressed(prefix + ".npz", X=X, U=U)
        Path(prefix + ".json").write_text(json.dumps(result, indent=2))
        print(
            prefix,
            result["cells"],
            len(y),
            result.get("L2_pct"),
            result.get("near_pct"),
            result["energy"],
            res,
            result["seconds"],
            flush=True,
        )


if __name__ == "__main__":
    stem = sys.argv[1]
    n, g, a, q, *modes = map(int, sys.argv[2:])
    run(stem, n, g, a, q, modes or [2])


def grid(cfg):
    from recipe import distribution

    case = cfg["case"]
    if "transfer" in cfg:
        from transfer import nested
        return nested(case, cfg["local"], 2, cfg.get("graded", False))[:2]
    if "mult" in cfg:
        from cubic import assemble_grid

        parts, X, _, _, _ = assemble_grid(case, cfg["local"], cfg["mult"])
    else:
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
    return parts, X


def element_controls(H, local, field):
    if len(H) == 64:
        return H[:, :3] / H[:, 3:], local @ field
    return local, field
