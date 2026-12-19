"""Post-score only. Where could the direct correction change the raw stress?"""

import json
from pathlib import Path
import sys
import numpy as np
from assess_wall import check, Field, Walls, ROOT, sampler
from readback import von_mises
from mark_wall import marker


def diagnostic(source):
    score = np.load("stresses.npz")
    old = np.load(ROOT / "docs/results/opening-bevel-fit/stresses.npz")
    field = Field()
    walls = Walls(field)
    # The archived pilot is opened here for comparison only.
    frame, masks = marker(source, field.job)
    ref = json.loads((source / "q8.json").read_text())["thb"]
    if ref != [np.flatnonzero(a[::2, ::2]).tolist() for a in masks[1:]]:
        raise ValueError("different pilot")
    xyz = old["xyz"]
    target = von_mises(old["P5"])
    U = np.load("two/u8.npy")
    V = U.copy()
    V[field.n :] = 0
    ev = sampler(field, walls, np.array([U, V]))
    parents = {p["id"]: p for p in field.body["parents"]}
    meta = {}

    def record(c, t, mat):
        x, v, s, j = ev(0)(c, t, mat)
        index = c["index"]
        active = index in walls.active
        if active:
            _, _, g = walls.evaluate(index, t, j)
            grad = np.max(abs(g), axis=(1, 2), initial=0.0)
        else:
            grad = np.zeros(len(t))
        meta[index] = (active, len(t))
        ans = np.zeros_like(s)
        ans[:, 0, 0] = index
        ans[:, 0, 1] = active
        ans[:, 0, 2] = grad
        return x, v, ans, j

    def probes(fn):
        return check.probe_cells(
            parents, field.cells, xyz.reshape(-1, 3), field.job["material"], fn
        ).reshape(score["two8"].shape)

    info = probes(record)
    basepart = probes(ev(1))
    total = score["two8"]
    np.testing.assert_allclose(probes(ev(0)), total, atol=1e-10, rtol=1e-10)
    print(
        "pilot masks identical; visited charts, enriched charts",
        len(meta),
        sum(v[0] for v in meta.values()),
    )
    from domain import af

    internal = {
        p for a, b, *_ in af.face_pairs(field.body, field.cells) for p in (a, b)
    }
    for i, j in np.ndindex(2, 2):
        a = info[i, j, :, 0, :]
        k = target[i, j].argmax()
        loc = ((xyz[i, j, k] - frame["origin"]) @ frame["axes"])[1:] / frame["h"][1:]
        marked = [
            int(mask[tuple((loc * 2**level).astype(int))])
            for level, mask in enumerate(masks)
            if level
        ]
        sides = [s for s in (0, 1) if (int(a[k, 0]), 1, s) in internal]
        print(
            "AB"[i],
            (j + 1) / 2,
            "mm, stations in enriched charts / all",
            int(a[:, 1].sum()),
            len(a),
            "pilot marks",
            marked,
            "peak internal v sides",
            sides,
            "peak cell",
            int(a[k, 0]),
            "enriched",
            bool(a[k, 1]),
            "at FEM peak: P5, unrefined, final minus direct functions, final, immersed",
            *[
                float(von_mises(s[i, j, k]))
                for s in (old["P5"], score["base8"], basepart, total, old["q8"])
            ],
        )


if __name__ == "__main__":
    diagnostic(Path(sys.argv[1]))
