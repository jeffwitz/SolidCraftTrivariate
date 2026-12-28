"""Summarize every series, keeping the fixed quadratic STEP comparator."""

import csv
import json
from pathlib import Path
import sys
import numpy as np
from parts import part
from shoulder_fields import sites


def change(a, b):
    return abs(a / b - 1) * 100


def metrics(row, ref):
    k = row["case"]
    d = part(k)
    ext = np.array(row["external"])
    f = np.linalg.norm(ext[:3])
    diff = ext + row["reaction"]
    assert np.array_equal(row["sites"], sites(k))
    m = dict(
        case=k,
        ndof=row["ndof"],
        work=row["work"],
        gap=change(row["work"], ref["work"]),
        volume_rel=abs(row["volume"] / d["V"] - 1),
        load_gap=change(f, np.pi * d["r"] ** 2),
        force_rel=np.linalg.norm(diff[:3]) / f,
        moment_rel=np.linalg.norm(diff[3:]) / (f * d["L"]),
    )
    for region, s in [("near", slice(72)), ("reserved", slice(72, None))]:
        for field in ("displacement", "stress", "vm"):
            a, b = [np.array(t[field])[s] for t in (row, ref)]
            m[region + "_" + field] = 100 * np.linalg.norm(a - b) / np.linalg.norm(b)
    return m


def summary(k):
    def read(label):
        r = json.loads(Path(f"{k}-{label}.json").read_text())
        assert r["case"] == k and r["load"] == "x"
        return r

    ref = read("fem-2-0.45")
    for tag in ("2-1.2", "2-0.75", "2-0.45", "3-0.75", "wall"):
        yield dict(series="fem-" + tag, **metrics(read("fem-" + tag), ref))
    for route in ["tiles", "matched"]:
        for level in [0, 1]:
            prefix = f"{route}-{level}-"
            base = read(prefix + "uniform-8")
            for mode in ["uniform", "axial", "both"]:
                tag = prefix + mode + "-8"
                row = read(tag)
                assert [s["rank"] for s in row["stats"]] == [
                    s["rank"] for s in base["stats"]
                ]
                if route == "matched":
                    assert all(s["partial"] == 0 for s in row["stats"])
                m = metrics(row, ref)
                if level == 1:
                    small = read(f"{route}-0-{mode}-8")
                    m["budget_change"] = change(small["work"], row["work"])
                yield dict(series=tag, **m)
            q = read(prefix + "both-12") if level == 0 else None
            if q:
                yield dict(
                    series=prefix + "both-12",
                    **metrics(q, ref),
                    quad_change=change(q["work"], row["work"]),
                )


if __name__ == "__main__":
    rows = [row for k in sys.argv[1:] for row in summary(k)]
    with open("shoulder.csv", "w") as out:
        w = csv.DictWriter(out, fieldnames=[*rows[0], "budget_change", "quad_change"])
        w.writeheader()
        w.writerows(rows)
