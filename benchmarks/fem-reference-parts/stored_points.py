"""Repeat all original direct solutions at the precise FieldCraft input triples."""

import argparse
import math
from pathlib import Path
import numpy as np

from ledger import read, rows
from shoulder import launch, CASE, REACH
from stress import principal, tensor
from summarise import write_csv


def comparison(analytic, stored, fc, i):
    if analytic["angles"] != stored["angles"] or stored["addresses"] != CASE["points"]:
        raise ValueError("the comparison stations changed")
    for item in (analytic, stored):
        if (
            fc["unknowns"] != item["free"]
            or abs(fc["energy"] / item["energy"] - 1) > 1e-6
        ):
            raise ValueError(f"unmatched original study {i}")
    for j, (host, probe, xyz) in enumerate(
        zip(fc["points"], stored["direct"], CASE["points"], strict=True)
    ):
        t = 5 * (j + 1)
        p = analytic["points"][analytic["angles"].index(t)]
        if (
            not probe
            or not math.dist(xyz, host["at"]) <= REACH
            or not math.dist(xyz, probe["at"]) <= REACH
            or not math.dist(xyz, p["at"]) <= REACH
        ):
            raise ValueError("unmatched inverse")
        api, a, b = principal(tensor([r["stress"] for r in (host, p, probe)]))
        if not np.isfinite([api, a, b]).all():
            raise ValueError("nonfinite reading")
        yield dict(
            setting=i,
            angle=t,
            unknowns=fc["unknowns"],
            parent_analytic=p["parent"],
            parent_stored=probe["parent"],
            distance_mm=math.dist(p["at"], probe["at"]),
            api_MPa=api,
            analytical_station_MPa=a,
            stored_station_MPa=b,
            raw_discrepancy_MPa=abs(api - a),
            same_input_discrepancy_MPa=abs(api - b),
        )


def check(raw, records):
    result = []
    for i, setting in enumerate(CASE["iga"]):
        [fc] = [
            r
            for r in rows(records)[1:]
            if all(r.get(k) == v for k, v in setting.items())
        ]
        filename = f"original-{i}.json"
        result.extend(
            comparison(
                read(raw / "native-diagnostic" / filename),
                read(raw / "stored" / filename),
                fc,
                i,
            )
        )
    return result


if __name__ == "__main__":
    opt = argparse.ArgumentParser(description=__doc__)
    opt.add_argument("binary", type=Path)
    opt.add_argument("body", type=Path)
    opt.add_argument("raw", type=Path)
    opt.add_argument("records", type=Path)
    opt.add_argument(
        "--record-failures",
        action="store_true",
        help="record both verdicts and continue to the independent host-address check",
    )
    args = opt.parse_args()
    out = args.raw / "stored"
    out.mkdir()
    for i, setting in enumerate(CASE["iga"]):
        launch(
            args.binary,
            args.body,
            setting,
            8,
            out / f"original-{i}.json",
            addresses=CASE["points"],
        )
    values = check(args.raw, args.records)
    write_csv(out / "stored.csv", values)
    for k in ("raw_discrepancy_MPa", "same_input_discrepancy_MPa"):
        print(k, max(r[k] for r in values))
    failures = [
        k
        for k in ("raw_discrepancy_MPa", "same_input_discrepancy_MPa")
        if any(r[k] > 0.01 for r in values)
    ]
    if failures:
        print("FAILED coordinate checks", failures, flush=True)
        if not args.record_failures:
            raise SystemExit("inspect the stored station addresses")
