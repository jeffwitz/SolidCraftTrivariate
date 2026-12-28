"""Verify the stored comparisons independently, using only CSV and Python."""

import csv
import math
from pathlib import Path
import sys

LOCAL = ["IGA previous", "IGA joint", "reviewed T2.4", "reviewed T2"]
LEVELS = ["own 1.6", "own 1.25", "own 1.0"]
TOL = 0.000002


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_table(path, labels):
    with path.open(newline="") as stream:
        header, *data = csv.reader(stream)
    require(header == labels and all(len(r) == len(labels) for r in data), path)
    rows = [list(map(float, row)) for row in data]
    require(all(math.isfinite(x) for row in rows for x in row), path)
    return rows


def columns(rows, labels):
    return {
        name: [x for row in rows for x in row[i : i + 3]]
        for i, name in zip(range(0, len(rows[0]), 3), ["points", *labels], strict=True)
    }


def fields(root, source):
    cols = ["IGA_precedent", "IGA_combine", "FEM_2.4", "FEM_2"]

    def xyz(labels):
        return [k + "_" + axis for k in labels for axis in "xyz"]

    local = columns(
        read_table(root / "deplacements_mm.csv", xyz(["position", *cols])), LOCAL
    )
    other = columns(
        read_table(
            source / "own_displacements_mm.csv",
            list("xyz") + xyz([k.replace(" ", "_") for k in LEVELS]),
        ),
        LEVELS,
    )
    require(
        len(local["points"]) == 960 and local["points"] == other["points"],
        "probe mismatch",
    )
    with (source / "comparison.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    require(
        all(
            math.isfinite(float(row[k]))
            for row in rows
            for k in ["half_work_Nmm", "signed_energy_pct", "displacement_pct"]
        ),
        "nonfinite comparison",
    )
    lookup = {(r["reference"], r["field"]): r for r in rows}
    keys = {
        (r, k)
        for r in ["reviewed T2", "own 1.0", "limit"]
        for k in LOCAL + LEVELS + ["limit"]
    }
    require(
        len(rows) == len(lookup) and lookup.keys() == keys,
        "missing or duplicate comparison",
    )
    [e] = read_table(root / "energies_Nmm.csv", cols)
    work = dict(zip(LOCAL, e, strict=True))
    for k in LEVELS:
        work[k] = float(lookup["own 1.0", k]["half_work_Nmm"])
    for (_, k), row in lookup.items():
        if k in work:
            require(
                work[k] > 0
                and math.isclose(work[k], float(row["half_work_Nmm"]), rel_tol=1e-10),
                k,
            )
    return work, local | other, lookup


def compare(work, values, k, ref):
    energy = 100 * (work[k] - work[ref]) / work[ref]
    disp = 100 * math.dist(values[k], values[ref]) / math.hypot(*values[ref])
    return energy, disp


def check(work, values, lookup):
    worst = 0.0
    print("reference,field,signed_half_work_pct,displacement_pct")
    for ref in ["reviewed T2", "own 1.0"]:
        for k in LOCAL + LEVELS:
            energy, disp = compare(work, values, k, ref)
            row = lookup[ref, k]
            worst = max(
                worst,
                abs(energy - float(row["signed_energy_pct"])),
                abs(disp - float(row["displacement_pct"])),
            )
            print(f"{ref},{k},{energy:+.6f},{disp:.6f}")
    require(worst <= TOL, f"printed comparisons disagree by {worst} pp")
    print(f"max rounding difference {worst:.9f} pp")
    for a, b in zip(LEVELS, LEVELS[1:]):
        e, u = compare(work, values, a, b)
        print(f"{a} vs {b}: {e:+.6f} {u:.6f}")


def delta(x, y):
    return [a - b for a, b in zip(x, y, strict=True)]


def fit(counts, ratio):
    x, y = [math.log(b / a) for a, b in zip(counts, counts[1:])]
    require(min(x, y) > 0, "node order")
    if ratio <= x / y:
        return None

    def model(p):
        return math.expm1(p * x) / (-math.expm1(-p * y))

    lo, hi = 0.0, 1.0
    while model(hi) < ratio:
        hi *= 2
    for _ in range(80):
        m = (lo + hi) / 2
        if model(m) < ratio:
            lo = m
        else:
            hi = m
    return hi, 1 / math.expm1(hi * y)


def sensitivity(work, values, lookup, counts):
    a, b, c = LEVELS
    d1, d2 = delta(values[b], values[a]), delta(values[c], values[b])
    cosine = math.fsum(x * y for x, y in zip(d1, d2)) / (
        math.hypot(*d1) * math.hypot(*d2)
    )
    print("nodes", *counts)
    print(f"displacement increment cosine {cosine:.6f}")
    for label, ratio in [
        ("energy", abs((work[b] - work[a]) / (work[c] - work[b]))),
        ("displacement", math.hypot(*d1) / math.hypot(*d2)),
    ]:
        result = fit(counts, ratio)
        if result is None:
            print(label, "no positive fit")
            continue
        exponent, factor = result
        limit = [u + factor * v for u, v in zip(values[c], d2)]
        print(f"{label} exponent {exponent:.6f} factor {factor:.6f}")
        if label == "energy":
            w = work[c] + factor * (work[c] - work[b])
            print(f"estimated energy correction {100 * abs(w - work[c]) / w:.6f}%")
            require(
                math.isclose(
                    w, float(lookup["limit", "limit"]["half_work_Nmm"]), rel_tol=1e-8
                ),
                "extrapolated energy",
            )
        for key in [c, "IGA joint", "reviewed T2"]:
            err = 100 * math.dist(values[key], limit) / math.hypot(*limit)
            print(f"{key} vs {label}-based displacement estimate {err:.6f}%")
            if label == "energy":
                require(
                    abs(err - float(lookup["limit", key]["displacement_pct"])) <= TOL,
                    "reviewer extrapolation",
                )


if __name__ == "__main__":
    if len(sys.argv) not in (3, 6):
        sys.exit("check.py ORIGINAL REVIEW [N1 N2 N3]")
    args = fields(*map(Path, sys.argv[1:3]))
    check(*args)
    if len(sys.argv) == 6:
        sensitivity(*args, list(map(int, sys.argv[3:])))
