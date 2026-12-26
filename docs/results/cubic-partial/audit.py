"""Audit stored paired fields without invoking either solver."""

from pathlib import Path
import json, csv, hashlib
import numpy as np

# Known controls in tools/column-elasticity/references/prototype.txt.
cases = {
    "13_two_stacked_bosses": (71745, 789.1023128472267, 62500.88453959968),
    "08_plate_boss_cut_by_step": (42207, 508.1379034221084, 38698.899510687916),
}


def read(stem, job, src):
    path = stem + "-" + job
    cfg = json.loads(Path(path + ".json").read_text())
    assert cfg["sha256"] == src
    with np.load(path + ".npz") as f:
        P, U, S = f["P"], f["U"], f["S"]
    assert P.shape == U.shape == (200, 3) and S.shape == (200, 3, 3)
    assert all(np.isfinite(x).all() for x in (P, U, S))
    return cfg, P, U, S


def gap(a, b):
    return 100 * np.linalg.norm(a - b) / np.linalg.norm(b)


def errors(a, b):
    assert np.array_equal(a[1], b[1])
    return [
        100 * abs(a[0]["work"] / b[0]["work"] - 1),
        gap(a[2], b[2]),
        gap(a[3], b[3]),
    ]


def summarize(stem):
    src = hashlib.sha256(Path(stem + ".body.json").read_bytes()).hexdigest()
    assert src in Path("protocol.md").read_text()
    data = {
        name: read(stem, name, src)
        for name in ("q2", "c6", "c4", "tet5", "tet2.5", "tet2")
    }
    n, w, v = cases[stem]
    base = data["q2"][0]
    assert (
        n == base["free"]
        and max(abs(base["work"] / w - 1), abs(base["volume"] / v - 1)) < 1e-8
    )
    for name in ("c6", "c4"):
        d = data[name][0]
        assert max(d[k] for k in ("nonlinear", "affine", "jump", "axial")) < 1e-8
        assert d["checks"] and d["shared"] and d["gauges"]
        assert abs(d["volume"] / v - 1) < 1e-6
    for coarse, fine in [("tet5", "tet2.5"), ("tet2.5", "tet2")]:
        ref = errors(data[coarse], data[fine])
        stable = max(ref[:2]) <= 0.5
        for name in (coarse, "q2", "c6", "c4"):
            cfg = data[name][0]
            vals = errors(data[name], data[fine])
            if name == coarse:
                verdict = "stable" if stable else "UNSTABLE"
            else:
                assert cfg["work"] > 0 and cfg["residual"] < 1e-8
                verdict = (
                    "FAIL"
                    if max(vals[:2]) > 0.5
                    else ("within" if stable else "indeterminate")
                )
            print(stem[:2], fine, name, *(round(x, 5) for x in vals), verdict)
            yield [
                stem,
                fine,
                name,
                cfg["free"],
                cfg.get("nnz", ""),
                cfg.get("factor_s", ""),
                cfg["peak_mib"],
                cfg["work"],
                *vals,
                verdict,
            ]


def diagnostic(stem):
    src = hashlib.sha256(Path(stem + ".body.json").read_bytes()).hexdigest()
    _, P, _, stress = read(stem, "c6", src)

    def distance(label):
        _, p, _, s = read(stem, label, src)
        assert np.array_equal(P, p)
        return np.linalg.norm(s - stress, axis=(1, 2))

    discrepancy = distance("tet2")
    change = distance("c4")
    order = np.argsort(-change)
    for i in np.argsort(-discrepancy):
        yield [
            stem,
            i,
            *P[i],
            discrepancy[i],
            100 * discrepancy[i] ** 2 / (discrepancy @ discrepancy),
            change[i],
            int(np.flatnonzero(order == i)[0]) + 1,
        ]


if __name__ == "__main__":
    rows = [row for stem in cases for row in summarize(stem)]
    with open("measurements.csv", "w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            "case reference field free nnz factor_s peak_mib work work_pct displacement_pct stress_pct global_gate".split()
        )
        writer.writerows(rows)

    with open("stress-diagnostic.csv", "w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            "case index x y z discrepancy_MPa share_squared_pct change_MPa rank_by_change".split()
        )
        for stem in cases:
            writer.writerows(diagnostic(stem))
