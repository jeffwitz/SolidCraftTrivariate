"""Paired fields, physical checks, and criteria fixed in level-faces/protocol.md."""

import numpy as np
from leaf_report import load, write
from level_body import verify
from level_sites import probes

GROUPS = {"lower": slice(0, 12), "upper": slice(12, 24), "exposed": slice(24, 36)}
REFERENCE = "fem-probe-0.85"
CHECK = "fem-probe-1.25"
FINAL = "nested-8-4"
ALIGNED = "aligned-8-4"
PREVIOUS = "nested-6-4"
QUAD = "nested-8-6"


def compare(d, k, tag, a, b, groups=GROUPS, locations=probes):
    if not np.array_equal(a["sites"], locations(k)) or a["sites"] != b["sites"]:
        raise ValueError("unpaired probes")
    force = d["area"]
    x, y = d.get("centroid", [(lft + rgt) / 2 for lft, rgt in d["foot"]])
    ext = np.array(a["external"])
    expected = force * np.array([0, 0, -1, -y, x, 0])
    residual = ext + a["reaction"]
    scale = force * d["L"]
    row = dict(
        case=k,
        series=tag,
        ndof=a["ndof"],
        work=a["work"],
        gap=100 * abs(a["work"] / b["work"] - 1),
        volume=abs(a["volume"] / d["V"] - 1),
        area=abs(a["area"] / force - 1),
        load=np.linalg.norm(ext[:3] - expected[:3]) / force,
        lever=np.linalg.norm(ext[3:] - expected[3:]) / scale,
        balance=np.linalg.norm(residual[:3]) / force,
        moment=np.linalg.norm(residual[3:]) / scale,
    )
    for group, s in groups.items():
        for field in ("stress", "displacement", "vm"):
            ref = np.array(b[field][s])
            row[f"{group}_{field}"] = (
                100 * np.linalg.norm(np.array(a[field][s]) - ref) / np.linalg.norm(ref)
            )
    if "stats" in a:
        p, q = a["stats"]
        row.update(
            base=p["elements"],
            top=q["elements"],
            residual=a["residual"],
            work_identity=abs(a["strain_work"] / a["work"] - 1),
            **{
                name: q[name]
                for name in (
                    "trace_rows",
                    "support",
                    "depth",
                    "trace_width",
                    "interpolated",
                )
            },
            **a["patch_test"],
            **a.get("spectrum", {}),
        )
    if not all(np.isfinite(v) for v in row.values() if not isinstance(v, str)):
        raise ValueError("invalid metric")
    return row


def checks(k, rows, groups=GROUPS, final=FINAL, previous=PREVIOUS, quad=QUAD):
    def gate(key, value, limit):
        return dict(case=k, metric=key, value=value, limit=limit, passed=value <= limit)

    for label, tag, disp, stress in [
        ("reference", CHECK, 1, 5),
        ("nested", final, 2, 10),
    ]:
        row = rows[tag]
        yield gate(label + "_work", row["gap"], disp)
        for group in groups:
            for field in ("stress", "displacement", "vm"):
                key = group + "_" + field
                yield gate(
                    label + "_" + key,
                    row[key],
                    disp if field == "displacement" else stress,
                )
    for name in ("volume", "area", "load", "lever", "balance", "moment", "residual"):
        yield gate(name, rows[final][name], 1e-6)
    for tag, label, tol in [(previous, "refinement", 1), (quad, "quadrature", 0.1)]:
        yield gate(label, 100 * abs(rows[tag]["work"] / rows[final]["work"] - 1), tol)


def points(k, data, groups=GROUPS, final=FINAL, aligned=ALIGNED):
    for group, sl in groups.items():
        for j in range(sl.start, sl.stop):
            ref = data[REFERENCE]
            x, y, z = ref["sites"][j]
            out = dict(case=k, group=group, site=j, x=x, y=y, z=z, fem_vm=ref["vm"][j])
            for label, tag in [
                ("nested", final),
                ("aligned", aligned),
                ("check", CHECK),
            ]:
                row = data[tag]
                out[label + "_vm"] = row["vm"][j]
                out[label + "_tensor_gap_MPa"] = np.linalg.norm(
                    np.subtract(row["stress"][j], ref["stress"][j])
                )
            yield out


def report():
    tests = []
    metrics = []
    sites = []
    for k in ("pocket", "boss"):
        d = verify(k)
        data = {
            tag: load(k, tag)
            for tag in [REFERENCE, CHECK, "nested-4-4", PREVIOUS, FINAL, QUAD, ALIGNED]
        }
        rows = {t: compare(d, k, t, a, data[REFERENCE]) for t, a in data.items()}
        metrics.extend(rows.values())
        tests.extend(checks(k, rows))
        sites.extend(points(k, data))
    write("fields.csv", metrics)
    write("criteria.csv", tests)
    write("sites.csv", sites)
    print("Checks", len(tests), "misses", [r for r in tests if not r["passed"]])


if __name__ == "__main__":
    report()
