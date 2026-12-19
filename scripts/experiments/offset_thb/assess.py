"""Post-solve assessment at the archived physical stations; no recovery."""

import json
from pathlib import Path
import sys
import numpy as np
import scipy.sparse as sp
import check
from run import require
from material_intervals import REF, inputs
from score import preload
from read_field import band_values, faces, stress
from ladder import ladder
from forms import pairs
from target import D

OLD = REF.parent / "dirichlet-crossing"


def reference():
    require(
        REF / "stresses.npz",
        "eacd156572c59e0be551caa54cb59668228a3c297a8b53a96ffdb6745264bcc5",
    )
    require(
        OLD / "stresses.npz",
        "2f1269454ad49ad3a9c14e83268a68186b41271944694c8fb0846dcfb0248f01",
    )
    fem = json.loads(
        require(
            OLD / "platen-fem.json",
            "52a5df5ebd227c6e16ea83b57b8b22125f816fa364ea59098b0631a648bb56cc",
        )
    )
    assert (
        fem["d"] == D and max(fem[k] for k in ("residual", "balance", "trace")) < 1e-8
    )
    return (
        np.load(REF / "stresses.npz")["xyz"],
        np.load(OLD / "stresses.npz")["Uref"],
        fem,
    )


def evaluate(tag, stage, mat, p, bands, *, additive=False):
    s, E, *_ = stage
    v = np.load(tag + ".npy").reshape(-1, 3)
    n = E.shape[1] * len(s[1].c)
    g = []
    for k in range(3):
        x, y, z = [sp.csr_matrix(a(p[:, j], int(j == k))) for j, a in enumerate(s)]
        g.append(pairs(pairs(x, z) @ E, y) @ v[:n])
    G = np.stack(g, axis=-1)
    v = v[n:]
    seams = []
    if additive or tag.startswith("offset"):
        for b, ids, t in bands:
            coef = v[: b.n].reshape(-1, b.shape[-1], 3)
            v = v[b.n :]
            G[ids] += band_values(b, coef, t)[-1]
            seams.append(faces(b, coef, mat))
    assert not len(v) and np.isfinite(G).all()
    return stress(G, mat).reshape(2, 2, -1, 3, 3), seams


def assess(tag, stage, mat, p, bands, xyz, target, fem, *, additive=False):
    field, seams = evaluate(tag, stage, mat, p, bands, additive=additive)
    record = json.loads(Path(tag + ".json").read_text())
    for key in ("reaction", "energy"):
        record[key + "_error"] = abs(record[key] / fem[key] - 1)
    lines = [
        check.score(xyz[i, k], field[i, k], target[i, k], k)
        for i, k in np.ndindex(2, 2)
    ]
    base = (
        max(record[k] for k in ("reaction_error", "energy_error")) <= 0.01
        and max(
            record[k] for k in ("balance", "residual", "base_imbalance", "work_error")
        )
        < 1e-8
        and record["trace"] < 1e-9
    )
    record.update(
        seams=seams,
        profiles=lines,
        base_pass=base,
        profiles_pass=all(line["passed"] for line in lines),
        seams_pass=all(a["passed"] for a in seams),
    )
    print(
        tag,
        record["free"],
        100 * record["reaction_error"],
        base,
        record["seams_pass"],
        [
            (
                round(100 * line["vm"], 4),
                round(100 * line["error"], 4),
                round(line["motion"], 4),
                line["passed"],
            )
            for line in lines
        ],
        flush=True,
    )
    np.save(tag + "-tensor", field)
    Path(tag + "-score.json").write_text(json.dumps(record, allow_nan=False))


def main(tags):
    xyz, target, fem = reference()
    d, j = inputs()
    stages = ladder(d)
    bands = preload(d, xyz)[2]
    p = (xyz.reshape(-1, 3) - d.origin) @ d.axes.T
    for tag in tags:
        if tag[-3] == "Y":
            from depth import stage

            current = stage(d)
        else:
            current = stages[int(tag[-3]) - 1]
        assess(tag, current, j["material"], p, bands, xyz, target, fem)


if __name__ == "__main__":
    main(sys.argv[1:])
