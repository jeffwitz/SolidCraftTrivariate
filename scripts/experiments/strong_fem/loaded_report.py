"""Evaluate the frozen tests and retain individual probe differences."""

from pathlib import Path
import json
import numpy as np
from cycle_report import compare
from leaf_report import load, write
from independent_layout import verify_body

GROUPS = {"cycle": slice(48), "opening": slice(48, 96), "active": slice(96, None)}
FINE = "hybrid-1-6-8"
RECURSIVE = "recursive-1-6-8"
STRIP = "strip-1-6-8"
QUAD = "hybrid-1-6-12"
COARSE = "hybrid-2-6-8"
FEM = "fem-short"
OTHER = "fem-probe-1.5"


def comparison(k, label, row, ref):
    assert np.array_equal(row["sites"], ref["sites"]) and len(row["sites"]) > 96
    out = compare(k, label, row, ref, GROUPS)
    if "stats" in row:
        stats = row["stats"][0]
        out.update(
            {
                name: stats[name]
                for name in (
                    "spans",
                    "passes",
                    "start",
                    "marked",
                    "after_strip",
                    "second_active",
                    "affine",
                )
            }
        )
        out.update(
            reduced=row["reduced"], residual=row["residual"], **row.get("spectrum", {})
        )
    if not all(
        np.isfinite(v) for v in out.values() if v is not None and not isinstance(v, str)
    ):
        raise ValueError("nonfinite metric")
    return out


def checks(k, results):
    ref = results[OTHER]
    fine = results[FINE]
    for tag in [COARSE, FINE]:
        assert results[tag]["passes"] == 2 and results[tag]["second_active"] > 0
    assert (
        len(json.loads(Path(k + ".active.json").read_text()))
        == 2 * fine["second_active"]
    )

    def gate(name, value, limit):
        return dict(
            case=k, metric=name, value=value, limit=limit, passed=value <= limit
        )

    for label, row, displacement, stress in [
        ("reference", ref, 1, 5),
        ("hybrid", fine, 2, 10),
    ]:
        yield gate(label + "_work", row["gap"], displacement)
        for group in GROUPS:
            for field in ("displacement", "stress", "vm"):
                key = group + "_" + field
                yield gate(
                    label + "_" + key,
                    row[key],
                    displacement if field == "displacement" else stress,
                )
    for name in ("volume_rel", "load_rel", "force_rel", "moment_rel", "residual"):
        yield gate(name, fine[name], 1e-6)
    for tag, name, limit in [(COARSE, "refinement", 1), (QUAD, "quadrature", 0.1)]:
        yield gate(name, 100 * abs(results[tag]["work"] / fine["work"] - 1), limit)
    for tag in (COARSE, FINE, STRIP, RECURSIVE):
        for name in ("high_res", "low_res"):
            yield gate(tag + "_" + name, results[tag][name], 1e-5)
    for tag in (STRIP, RECURSIVE):
        yield gate(
            "condition_ratio_to_" + tag, fine["kappa"] / results[tag]["kappa"], 10
        )


def pointwise(k, ref, fine, other):
    for group, sl in GROUPS.items():
        for j in range(len(ref["sites"]))[sl]:
            x, y, z = ref["sites"][j]

            def gap(row):
                return np.linalg.norm(np.subtract(row["stress"][j], ref["stress"][j]))

            yield dict(
                case=k,
                group=group,
                index=j,
                x=x,
                y=y,
                z=z,
                iga_vm=fine["vm"][j],
                fem_vm=ref["vm"][j],
                iga_tensor_MPa=gap(fine),
                fem_tensor_MPa=gap(other),
            )


def report():
    rows = []
    tests = []
    points = []
    for k in ("M7", "M8"):
        verify_body(k)
        ref = load(k, FEM)
        data = {
            tag: load(k, tag) for tag in (OTHER, COARSE, FINE, QUAD, STRIP, RECURSIVE)
        }
        results = {tag: comparison(k, tag, row, ref) for tag, row in data.items()}
        for metrics in results.values():
            rows.append(dict(reference=FEM, reference_ndof=ref["ndof"], **metrics))
        tests.extend(checks(k, results))
        points.extend(pointwise(k, ref, data[FINE], data[OTHER]))
    write("comparison.csv", rows)
    write("checks.csv", tests)
    write("probes.csv", points)
    print("Checks", len(tests), "misses", [row for row in tests if not row["passed"]])


if __name__ == "__main__":
    report()
