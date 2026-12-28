"""Evaluate the frozen closed-profile gates. Retain failed rows."""

import json
from pathlib import Path
from leaf_report import load, write
from level_report import compare, checks, REFERENCE, CHECK
from spline_body import verify
from spline_cases import CASES, GROUPS, probes

FINAL, PREV, QUAD = "nested-3-8", "nested-2-8", "nested-3-12"


def results(k):
    d = verify(k)
    tags = [REFERENCE, CHECK, PREV, FINAL, QUAD]
    data = {t: load(k, t) for t in tags}
    for t, value in data.items():
        if value["case"] != k or value["load"] != "z":
            raise ValueError("unpaired case")
        if t.startswith("nested"):
            if t != f"nested-{value['n']}-{value['gauss']}":
                raise ValueError("incorrect refinement")
        elif value["degree"] != 3 or t != f"fem-probe-{value['local']}":
            raise ValueError("incorrect reference")
    rows = {
        t: compare(d, k, t, a, data[REFERENCE], GROUPS, probes) for t, a in data.items()
    }
    gates = list(checks(k, rows, GROUPS, FINAL, PREV, QUAD))
    return rows, gates


def geometry(k):
    d = verify(k)
    m = json.loads(Path(k + ".material.json").read_text())
    count = len(json.loads(Path(k + ".native.json").read_text())["parents"])
    if (
        f'{k} {{"Regular": {count}}}'
        not in Path(k + ".controls").read_text().splitlines()
    ):
        raise ValueError("missing regularity evidence")
    return dict(
        case=k,
        parents=count,
        regular=count,
        volume=d["V"],
        area=d["area"],
        host=json.loads(Path(k + ".metrics.json").read_text())["bodies"][0][
            "volume_mm3"
        ],
        step=d["volumes"][0],
        native_step=d["volumes"][1],
        freecad_raw=m["step"],
        freecad_native_raw=m["native_step"],
        missing=m["missing"],
        extra=m["extra"],
    )


def sites():
    """Publish the primary comparison so group norms can be recomputed."""
    for k in CASES:
        ref, trial = load(k, REFERENCE), load(k, FINAL)
        for group, sl in GROUPS.items():
            for i in range(sl.start, sl.stop):
                x, y, z = ref["sites"][i]
                row = dict(case=k, group=group, site=i, x=x, y=y, z=z)
                for label, data in (("fem", ref), ("iga", trial)):
                    for j, axis in enumerate("xyz"):
                        row[f"{label}_u{axis}"] = data["displacement"][i][j]
                        for m in range(j, 3):
                            row[f"{label}_s{axis}{'xyz'[m]}"] = data["stress"][i][j][m]
                    row[f"{label}_vm"] = data["vm"][i]
                yield row


if __name__ == "__main__":
    write("geometry.csv", map(geometry, CASES))
    fields = []
    criteria = []
    for case in CASES:
        rows, gates = results(case)
        fields.extend(rows.values())
        criteria.extend(gates)
        failed = [g["metric"] for g in gates if not g["passed"]]
        print(case, len(gates), failed)
    write("fields.csv", fields)
    write("sites.csv", sites())
    write("criteria.csv", criteria)
    k = "rim-concave-inside"
    d = verify(k)
    fine = load(k, "fem-probe-0.6")
    write(
        "reference.csv",
        (
            compare(d, k, t, load(k, t), fine, GROUPS, probes)
            for t in (REFERENCE, FINAL, "fem-probe-0.6")
        ),
    )
