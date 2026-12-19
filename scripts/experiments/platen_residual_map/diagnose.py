"""Keep the failing q6 diagonal; isolate the cosine-station error on its row."""

import json
from pathlib import Path
import numpy as np
from probes import grid, moduli
from maps import distances, label, score
from restricted import matrix
from material_intervals import chart, stations, quad
from global_work import intervals


def main():
    _, mat, t, stage, s = grid()
    where = label(distances(t.physical, s), 2) == 0
    shape = tuple(len(s[k].c) for k in (0, 2, 1))
    _, valid = score(s, 6)
    selected = where & (np.indices(shape)[1].ravel() == shape[1] - 1) & valid[:, 2]
    i, _, j = np.unravel_index(np.flatnonzero(selected), shape)
    k = matrix(6, t, s, mat, i, j).diagonal()
    diag = np.load("global6.npz")["energy"][selected, 2]
    r = np.argmax(abs(k / diag - 1))
    x, y, z = s
    d = t.physical
    (a, b), (c, e), _ = d.box
    intervals(t, s, stage[0], 6)
    kx, ky, _ = [np.union1d(A.t, B.t) for A, B in zip(s, stage[0])]
    _, events = chart(d.bore, ky)
    lam, mu = moduli(mat)
    vals = np.zeros(2)
    for inset, h, w in t.cap_rule(6):
        if h <= z.t[-4]:
            continue
        px = np.unique(np.clip(np.r_[kx, events], a + inset, b - inset))
        ys, wy = quad(np.clip(ky, c + inset, e - inset), 3)
        yy, dy = [wy @ (y(ys, jj)[:, j[r]] ** 2) for jj in (0, 1)]
        for n, (xs, wx) in enumerate((stations(px, 6), quad(px, 3))):
            xx, dx = [wx @ (x(xs, jj)[:, i[r]] ** 2) for jj in (0, 1)]
            vals[n] += w * (
                mu * z(h)[-1] ** 2 * (xx * dy + dx * yy)
                + (lam + 2 * mu) * z(h, 1)[-1] ** 2 * xx * yy
            )
    out = dict(
        index_xyz=[int(i[r]), int(j[r]), shape[1] - 1],
        native=diag[r],
        restricted=k[r],
        cosine=vals[0],
        linear_gauss=vals[1],
    )
    print(out)
    Path("q6-failure.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
