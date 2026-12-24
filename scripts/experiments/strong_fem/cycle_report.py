"""Paired work, equilibrium and physical field comparisons."""

import csv
from fractions import Fraction as F
import json
from pathlib import Path
import sys
import numpy as np
from parts import part
from cycle_sites import probes, SEGMENTS

ORDER = (3, 16, 13, 4)
MODES = ("uniform", "graded", "transfer")
REGIONS = {"cycle": slice(48), "holes": slice(48, None)}
REGIONS.update({f"join{i}": slice(12 * j, 12 * j + 12) for j, i in enumerate(ORDER)})


def verify(k):
    native = json.loads(Path(k + ".native.json").read_text())
    material = json.loads(Path(k + ".material.json").read_text())
    d = part(k)
    assert material["missing"] == material["extra"] == 0
    assert np.allclose(*material["bbox"], rtol=0, atol=1e-8)
    for key in ["native_step", "step"]:
        assert abs(material[key] / d["V"] - 1) < 1e-6
    current = "patch2_layer0"
    start, end = F(0), F(1)
    for idx, segment in zip(ORDER, SEGMENTS):
        join = native["interfaces"][idx]
        a, b = join["first"], join["second"]
        if a["parent"] != current:
            a, b = b, a
        assert a["parent"] == current and a["axis"] == b["axis"] == 0
        assert a["upper"] == (idx == 3) and b["upper"] == (idx != 4)
        current = b["parent"]
        orient = join["orientation"]
        assert not orient["swap"] and not orient["flip_second"]
        assert [F(*t) for t in a["domain"][0]] == [0, 1]
        left, r = [F(*t) for t in b["domain"][0]]
        if orient["flip_first"]:
            left, r = r, left
        start, end = [left + (r - left) * x for x in (start, end)]
        parent = next(t for t in native["parents"] if t["id"] == a["parent"])
        side = np.reshape(parent["controls"], (*parent["shape"], 4))[
            -int(a["upper"]), :, 0
        ]
        xy = side[:, :2] / side[:, 3:]
        expected = np.array(segment) * [1, d["D"] / 140]
        assert np.allclose(xy[[0, -1]], expected, atol=1e-9, rtol=0) or np.allclose(
            xy[[-1, 0]], expected, atol=1e-9, rtol=0
        )
        assert (
            np.max(
                abs(
                    np.linalg.det(
                        np.stack(
                            [xy - xy[0], np.broadcast_to(xy[-1] - xy[0], xy.shape)],
                            axis=1,
                        )
                    )
                )
            )
            < 1e-9
        )
    assert current == "patch2_layer0" and (start, end) == (0, F(7, 16))


def compare(k, label, row, ref, regions=REGIONS):
    assert row["case"] == k and row["load"] == "z"
    assert np.array_equal(row["sites"], probes(k))
    d = part(k)
    f = d["H"] * d["D"]
    ext = np.array(row["external"])
    res = ext + row["reaction"]
    stats = row.get("stats", [{}])[0]
    m = dict(
        case=k,
        series=label,
        ndof=row["ndof"],
        rank=stats.get("rank"),
        masters=stats.get("masters"),
        width=stats.get("width"),
        work=row["work"],
        gap=100 * abs(row["work"] / ref["work"] - 1),
        volume_rel=abs(row["volume"] / d["V"] - 1),
        load_rel=np.linalg.norm(ext[:3] + [0, 0, f]) / f,
        force_rel=np.linalg.norm(res[:3]) / f,
        moment_rel=np.linalg.norm(res[3:]) / (f * d["L"]),
    )
    for region, s in regions.items():
        for field in ("displacement", "stress", "vm"):
            a, b = [np.array(t[field])[s] for t in (row, ref)]
            m[region + "_" + field] = 100 * np.linalg.norm(a - b) / np.linalg.norm(b)
    return m


def summary(k, extra):
    verify(k)

    def read(label):
        return json.loads(Path(f"{k}-{label}.json").read_text())

    ref = read("fem-probe-2.0" if extra else "fem-2-6")
    tags = (
        ["fem-probe-2.5", "fem-probe-2.0", "fem-2-6", "fem-3-10"]
        if extra
        else ["fem-2-10", "fem-2-8", "fem-2-6", "fem-3-10"]
    )
    for tag in tags:
        yield compare(k, tag, read(tag), ref)
    for mode in MODES:
        for n in [6] if extra else [3, 4, 6]:
            tag = f"{mode}-{n}-8"
            m = compare(k, tag, read(tag), ref)
            if n == 6:
                m["change"] = 100 * abs(read(f"{mode}-4-8")["work"] / m["work"] - 1)
            yield m
    if not extra:
        tag = "transfer-4-12"
        m = compare(k, tag, read(tag), ref)
        m["quadrature"] = 100 * abs(m["work"] / read("transfer-4-8")["work"] - 1)
        yield m


if __name__ == "__main__":
    extra = sys.argv[1] == "extra"
    rows = [
        row for k in (["M"] if extra else sys.argv[1:]) for row in summary(k, extra)
    ]
    with open("local-reference.csv" if extra else "cycle.csv", "w") as out:
        w = csv.DictWriter(
            out, fieldnames=[*rows[0], "change", "quadrature"], lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)
