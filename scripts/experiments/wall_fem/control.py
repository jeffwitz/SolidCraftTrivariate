"""Read the independent archived immersed solution; inspect its actual leaf jets."""

import gzip
import json
import sys
from pathlib import Path
import numpy as np
from model import quad, check, OUT
from compare import score, reference

base = Path(__file__).resolve().parents[3]
sys.path.extend(
    str(base / k) for k in ("scripts", "scripts/experiments", "tests/references")
)
import physical_thb as mech  # noqa: E402

MAT = {"young_mpa": 70000.0, "poisson": 0.33}


def pairs(lay, ny):
    m = lay["lookup"]
    if m.ndim == 3:
        count = len(lay["levels"])
        for axis in range(3):
            lines = np.moveaxis(m, axis, 0)
            p, q = lines[:-1], lines[1:]
            sel = p != q
            pairs = np.unique(p[sel].astype(np.int64) * count + q[sel])
            yield pairs // count, pairs % count
        return
    n = len(lay["levels"])
    pair = []
    for i in range(2):
        a, b = np.moveaxis(m, i, 0)[:-1], np.moveaxis(m, i, 0)[1:]
        code = np.unique((a.astype(np.int64) * n + b)[a != b])
        pair.append(np.c_[code // n, code % n])
    rows = lay["rows"]
    col = np.empty((ny, n), int)
    k = 0
    for a, o, p in zip(rows, lay["offsets"], lay["offsets"][1:]):
        col[:, o:p] = np.arange(k, k + len(a)).reshape(ny, -1)
        k += len(a)
    yield col[:-1].ravel(), col[1:].ravel()
    for a in pair:
        yield col[:, a[:, 0]].ravel(), col[:, a[:, 1]].ravel()


def leaf_check(sol):
    frame, masks, lay = mech.layout(sol)
    trans, _ = mech.transform(frame, masks, lay)
    coef = np.array(sol["coefficients"])
    nodes = np.vstack([(a @ coef)[idx] for a, idx in trans])
    assert len(nodes) == len(lay["levels"]) * (frame["n"][0] if lay["lookup"].ndim == 2 else 1)
    steps = np.vstack(
        [
            np.tile(
                frame["h"]
                / (
                    lay["scales"][depth] if "scales" in lay else [1, 2**depth, 2**depth]
                ),
                (len(r), 1),
            )
            for depth, r in enumerate(lay["rows"])
        ]
    )
    lo = np.vstack(lay["rows"]) * steps
    t, _ = quad(4, 2)
    stats = []

    def evaluate(ids, x):
        h = steps[ids, None, :]
        u = (x - lo[ids, None, :]) / h
        assert u.min() > -1e-10 and u.max() < 1 + 1e-10
        val, d = mech.pg.shapes(u.reshape(-1, 3), np.ones(3))
        d /= np.repeat(h, 16, axis=0)
        return mech.pg.elastic_field(
            frame["axes"], val, d, nodes[ids].repeat(16, axis=0), MAT
        )[1]

    for axis, (left, right) in enumerate(pairs(lay, frame["n"][0])):
        tang = np.insert(t, axis, 0.0, axis=1)
        normal = frame["axes"][:, axis]
        top = np.zeros(2)
        for k in range(0, len(left), 800):
            i = left[k : k + 800]
            j = right[k : k + 800]
            a = np.maximum(lo[i], lo[j])
            b = np.minimum(lo[i] + steps[i], lo[j] + steps[j])
            assert abs((a - b)[:, axis]).max() < 1e-10
            x = a[:, None, :] + tang * (b - a)[:, None, :]
            delta = evaluate(i, x) - evaluate(j, x)
            top = np.maximum(
                top,
                [
                    np.linalg.norm(delta, axis=(1, 2)).max(),
                    np.linalg.norm(delta @ normal, axis=1).max(),
                ],
            )
        stats.append(
            dict(
                contacts=len(left),
                transitions=int(np.any(steps[left] != steps[right], axis=1).sum()),
                tensor=top[0],
                traction=top[1],
            )
        )
        print(axis, stats[-1])
    return stats


def control():
    folder = base / "docs/results/mixed-matched-five"
    path = folder / "mixed16.json.gz"
    row = json.loads((folder / "metrics.json").read_text())["fields"]["mixed16"]
    check(path, row["solution_sha256"])
    with gzip.open(path, "rt") as f:
        sol = json.load(f)
    stats = leaf_check(sol)
    xyz, ref, _ = reference()
    s = mech.evaluator(sol)(xyz.reshape(-1, 3), MAT)[1].reshape(ref.shape)
    profiles = [score(xyz[a, b], s[a, b], ref[a, b], b) for a, b in np.ndindex(2, 2)]
    print("profiles", [(r["vm"], r["motion"]) for r in profiles])
    np.save(OUT / "control.npy", s)
    (OUT / "control.json").write_text(
        json.dumps(
            dict(
                jumps=stats,
                profiles=profiles,
                energy=row["strain_energy_n_mm"],
                passed=bool(
                    all(r["passed"] for r in profiles)
                    and max(max(r["tensor"], r["traction"]) for r in stats) <= 1e-5
                ),
            ),
            indent=2,
            allow_nan=False,
        )
        + "\n"
    )


if __name__ == "__main__":
    control()
