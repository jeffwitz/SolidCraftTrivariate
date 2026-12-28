"""Evaluate the frozen criteria separately from additional diagnostics."""

import csv
import json
from pathlib import Path
import numpy as np
from parts import part


def change(a, b):
    return abs(a / b - 1) * 100


def read(name, load):
    return [
        r
        for r in map(json.loads, Path(name).read_text().splitlines())
        if r["load"] == load
    ]


def balance(r, length):
    f = np.array(r["external"])
    scale = np.linalg.norm(f[:3])
    diff = f + r["reaction"]
    return np.linalg.norm(diff[:3]) / scale, np.linalg.norm(diff[3:]) / (scale * length)


def results(k):
    d = part(k)
    material = json.load(open(k + ".material.json"))
    host = json.load(open(k + ".metrics.json"))["bodies"]
    assert len(host) == 1 and host[0]["closed"]
    mat = [host[0]["volume_mm3"], material["step"], material["native_step"]]
    assert material["missing"] == material["extra"] == 0
    assert np.allclose(*material["bbox"], rtol=0, atol=1e-8)
    length = max(material["bbox"][0][3:])
    for name in ["z"] if k.startswith("M") else ["x", "z"]:
        trace = read(k + ".iga.jsonl", name)
        control = Path("matched") / (k + ".iga.jsonl")
        matched = read(control, name) if control.exists() else []
        fem = read(k + ".fem.jsonl", name)
        iga = [r for r in trace if r["gauss"] == 8]
        assert [x["n"] for x in iga] == [1, 2, 4, 5]
        assert [x["h"] for x in fem] == {
            "B": [6, 4, 2.5, 1.75],
            "S": [5, 3.5, 2.25, 1.6],
            "M": [16, 11, 8, 6],
        }[k[0]]
        (quad,) = [x for x in trace if x["gauss"] == 12 and x["n"] == 2]
        qdiff = change(quad["work"], iga[1]["work"])
        main = iga[:3] + [quad] + fem[:3]
        force, moment = np.max([balance(r, length) for r in main], axis=0)
        volume = max(
            abs(v / d["V"] - 1)
            for v in mat
            + [r["volume"] for r in iga[:3] + [quad]]
            + [r["step"] for r in fem[:3]]
        )
        err = change(iga[2]["work"], fem[2]["work"])
        di = change(iga[1]["work"], iga[2]["work"])
        df = change(fem[1]["work"], fem[2]["work"])
        extra = change(iga[3]["work"], fem[3]["work"])
        checks = {
            "gap": err <= 2,
            "iga": di <= 1,
            "fem": df <= 1,
            "quadrature": qdiff <= 0.1,
            "volume": volume <= 1e-6,
            "force": force < 1e-6,
            "moment": moment < 1e-6,
        }
        tag = (
            "reserved"
            if k in ["B2", "S2"]
            else "supplement"
            if k in ["M2", "M3"]
            else "development"
        )
        rec = dict(
            case=k,
            load=name,
            group=tag,
            iga_work=iga[2]["work"],
            fem_work=fem[2]["work"],
            gap_pct=err,
            iga_change_pct=di,
            fem_change_pct=df,
            quad_pct=qdiff,
            max_force_residual=force,
            max_moment_residual=moment,
            max_volume_error=volume,
            status="pass"
            if all(checks.values())
            else "failed " + ",".join(c for c, b in checks.items() if not b),
            diagnostic_gap_pct=extra,
            diagnostic_iga_change_pct=change(iga[2]["work"], iga[3]["work"]),
            diagnostic_fem_change_pct=change(fem[2]["work"], fem[3]["work"]),
        )
        print(
            k,
            name,
            *(
                round(rec[v], 4)
                for v in [
                    "gap_pct",
                    "iga_change_pct",
                    "fem_change_pct",
                    "diagnostic_gap_pct",
                    "diagnostic_iga_change_pct",
                    "diagnostic_fem_change_pct",
                ]
            ),
            rec["status"],
        )
        if matched:
            assert all(s["partial"] == 0 for r in matched for s in r["stats"])
            assert matched[-1]["n"] == 4
        yield dict(
            summary=rec,
            iga=iga,
            fem=fem,
            quadrature=quad,
            matched=matched,
            geometry=material,
        )


rows = [row for k in ["M", "M3", "B", "B2", "S", "S2", "M2"] for row in results(k)]
assert len(rows) == 11
with open("summary.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=rows[0]["summary"], lineterminator="\n")
    w.writeheader()
    w.writerows(x["summary"] for x in rows)
Path("runs.json").write_text(json.dumps(rows, allow_nan=False, indent=1) + "\n")
print(
    "maxima",
    [
        (k, max(a["summary"][k] for a in rows))
        for k in (
            "quad_pct",
            "max_force_residual",
            "max_moment_residual",
            "max_volume_error",
        )
    ],
)
