"""One common depth indicator from the unaugmented middle-level solution."""

import json
from pathlib import Path
from time import perf_counter
import numpy as np

from material_intervals import inputs, domain
from ladder import ladder, insert, greville
from forms import matrix, patch


def stage(d, knots=None):
    if knots is None:
        knots = json.loads(Path("marks.json").read_text())["knots"]
    (x, y, z), *rest = ladder(d)[1]
    return ((x, insert(y, knots)[0], z), *rest)


def tests(y, knots):
    for t in knots:
        child, P = insert(y, [t])
        # Last column of full Q spans the 1D complement in coefficient space.
        perp = np.linalg.qr(P.toarray(), mode="complete")[0][:, -1]
        i = next(
            i for i in np.argsort(abs(greville(child) - t)) if abs(perp[i]) > 1e-10
        )
        _, F = insert(child, knots[knots != t])
        yield F[:, i].toarray().ravel()


def mark():
    now = perf_counter()
    d, j = inputs()
    (x, y, z), E, c, *_ = ladder(d)[1]
    t = np.unique(y.t)
    knots = np.setdiff1d(np.r_[(t[1:] + t[:-1]) / 2, d.depth], t)
    Y, P = insert(y, knots)
    s = (x, Y, z)
    D, _, info = domain(d, s, 6)
    K = matrix(s, E, D, j["material"])
    info.update(patch(K, c, s, j["material"], info["volume"]))
    u = np.load("../bulk2q6.npy").reshape(len(c), -1, 3)
    v = np.einsum("ij,kjc->kic", P.toarray(), u)
    residual = (K @ v.ravel()).reshape(v.shape)
    # Only the diagonal XZ and component blocks enter each test's work.
    forms = np.zeros((len(c), 3, len(Y.c), len(Y.c)))
    for k in range(3):
        for r in range(3):
            lines = K.diagonal(3 * r)[k::3]
            for i in range(len(Y.c) - r):
                forms[:, k, i, i + r] = lines[i :: len(Y.c)] * (2 if r else 1)
    # Off-diagonal products were counted twice by symmetry.
    weights = []
    for a in tests(y, knots):
        energy = np.einsum("icjk,j,k->ic", forms, a, a)
        defect = np.einsum("ijc,j->ic", residual, a)
        allowed = energy > K.diagonal().max() * 1e-11
        allowed[c[:, 1] == z.t[0]] = False
        if np.any(
            (a != 0) & (Y.t[3:] > d.radius) & (Y.t[:-3] < d.box[1, 1] - d.radius)
        ):
            allowed[c[:, 1] == z.t[-1], 2] = False
        weights.append(float(np.sum(defect[allowed] ** 2 / energy[allowed])))
    chosen = np.sort(knots[np.argsort(weights)[-6:]])
    info.update(
        knots=chosen.tolist(),
        candidates=knots.tolist(),
        indicators=weights,
        pilot_s=perf_counter() - now,
    )
    print(info, flush=True)
    Path("marks.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    mark()
