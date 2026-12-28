"""Compare every free basis coefficient and geometry restriction across the wall."""

import json
from pathlib import Path
import numpy as np
from mesh import restrict
from recipe import cuts
from transfer import nested, prolong


def audit(case, m, graded=False):
    e, X, t, d, a, err = nested(case, m, 2, graded)
    P, fixed = prolong("side" if case == "boss" else case, X, t, d, a)
    free = np.setdiff1d(np.arange(len(X)), list(d))
    witness = (3 * free[:, None] + np.arange(3))[~fixed[free]]
    sub = P[witness]
    assert len(witness) == P.shape[1] and sub.nnz == len(witness)
    assert (
        np.array_equal(sub.indices, np.arange(len(witness))) and (sub.data == 1).all()
    )
    halves = [np.kron(restrict(3, r).astype(float), np.eye(4)) for r in cuts(2)]
    coarse = {}
    fine = {}
    for h, ids, R, _, _, (i, j, k, u, v, w) in e:
        if not ((j == 1 and v[1] == 1) or (j == 2 and v[0] == 0 and k <= 1)):
            continue
        face = np.arange(64).reshape(4, 4, 4)[:, -1 if j == 1 else 0, :].ravel()
        H = h[face]
        num = R[face] * H[:, 3, None]
        # Compare scalar rows before restraints so every vector component follows.
        master = sorted(set().union(*(set(d.get(p, {p: 1})) for p in ids)))
        col = {p: b for b, p in enumerate(master)}
        L = np.zeros((64, len(master)))
        for b, p in enumerate(ids):
            for q, c in d.get(p, {p: 1}).items():
                L[b, col[q]] = c
        net = np.column_stack([H, num @ L])
        if j == 1:
            mid = sum(u) / 2
            for interval, B in zip(((u[0], mid), (mid, u[1])), halves):
                coarse[i, k, interval, w] = master, B @ net
        else:
            fine[i, k, u, w] = master, net
    assert coarse.keys() == fine.keys() and coarse
    for key, (ids, A) in coarse.items():
        names, B = fine[key]
        delta = np.zeros((16, 4 + len(d) + len(X)))
        for columns, N, sign in [(ids, A, 1), (names, B, -1)]:
            delta[:, [0, 1, 2, 3] + [4 + p for p in columns]] += sign * N / N[0, 3]
        err = max(err, abs(delta).max())
    assert err < 1e-8
    for q in [6] if m == 8 or graded else [6, 9]:
        cfg = json.loads(
            Path(
                "shelf-graded.json" if graded else f"transfer-{case}-{m}-{q}.json"
            ).read_text()
        )
        assert len(witness) == cfg["free"]
    return dict(subfaces=len(coarse), coeff_max=err, rank=len(witness))


if __name__ == "__main__":
    results = {}
    for case in ("step", "boss", "end"):
        for m in (8, 12):
            key = f"{case}-{m}"
            results[key] = audit(case, m)
            print(key, results[key], flush=True)
    Path("transfer-traces.json").write_text(json.dumps(results, indent=2))
