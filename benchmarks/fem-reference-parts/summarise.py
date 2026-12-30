"""Verify the frozen ledger, then compare energies without assuming monotonicity.

Every setting is retained. The lug energy baseline uses the separate unprobed
tetrahedra. The point comparison uses the bore probes in both methods.
"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

from ledger import HERE, TET, case_files, levels, read, rows, sha, validate
from records import check, dump
from run_all import LUG, tetra_records


def read_checked(root, path):
    case = read(path)
    name = case["name"]
    base = root / name
    src = base / "design"
    inputs = check(src)
    if inputs["case"] != sha(path):
        raise ValueError(f"{name}: case mismatch")
    volume = read(src / "records.jsonl")["volume"]
    step = sha(src / (name + ".step"))
    surfaces = read(src / "surfaces.json")
    if surfaces["sha256"] != step:
        raise ValueError("unverified STEP")

    def verify(path):
        ids = check(path)
        if (
            ids["step"] != step
            or ids["faces"] != sha(src / "surfaces.json")
            or ids["study"] != sha(src / (name + ".fc"))
            or ids["case"] != inputs["case"]
        ):
            raise ValueError(f"{path}: case, STEP, study or face transfer changed")
        return ids

    def tet(embedded):
        group = base / ("tet" if embedded else "plain")
        for i in range(len(levels(case))):
            ids = verify(group / str(i))
            if ids["index"] != i or ids["embedded"] != embedded:
                raise ValueError(f"{group}: wrong observation grid")
        tet_rows = tetra_records(group, case)
        validate(case if embedded else dict(case, points=[]), TET, tet_rows, volume)
        return tet_rows

    verify(base / "iga")
    if sha(base / "iga" / (name + ".step")) != step:
        raise ValueError("solves use different STEP files")
    meta, *iga = rows(base / "iga" / "records.jsonl")
    if meta["case"] != name or abs(meta["volume"] / volume - 1) > 1.0e-6:
        raise ValueError("reloaded drawing mismatch")
    validate(case, "IGA", iga, volume)
    pairs = tet(True)
    return iga, pairs, tet(False) if name == LUG else pairs


def grid(row):
    if row["method"] == "IGA":
        return row["resolve"].removeprefix("native_")
    return "graded" if row["graded"] else "uniform"


def entry(row):
    return dict(
        case=row["case"],
        step=row["step"],
        method=row["method"],
        grid=grid(row),
        size_mm=row.get("spacing", row.get("size")),
        unknowns=row.get("unknowns"),
        strain_energy_mJ=row.get("energy"),
        max_displacement_mm=row.get("umax"),
        status="solved"
        if "energy" in row
        else "refused"
        if "refused" in row
        else "skipped",
        note=row.get("refused", row.get("skipped", "")),
    )


def identity(r):
    return r["case"], r["step"], r["method"], r["grid"], float(r["size_mm"])


def index(data):
    lookup = {}
    for r in data:
        key = identity(r)
        if key in lookup:
            raise ValueError(f"duplicate {key}")
        lookup[key] = r
    return lookup


def best(entries, method):
    return max(
        (s for s in entries if s["method"] == method and s["strain_energy_mJ"]),
        key=lambda s: float(s["strain_energy_mJ"]),
    )


def agreement(new, old):
    previous = index(old)
    diff = []
    for key, current in index(new).items():
        prior = previous.pop(key, None)
        if prior is None:
            diff.append(
                dict(key=key, status=current["status"], change="not in original ledger")
            )
            continue
        status = "solved" if prior["strain_energy_mJ"] else "refused"
        if current["status"] != status:
            diff.append(dict(key=key, status=current["status"], change=f"was {status}"))
        elif status == "solved" and current["method"] == "IGA":
            rel = current["strain_energy_mJ"] / float(prior["strain_energy_mJ"]) - 1
            if int(prior["unknowns"]) != current["unknowns"] or abs(rel) > 1e-5:
                diff.append(
                    dict(
                        key=key,
                        status="drift",
                        change=rel,
                        unknowns=current["unknowns"],
                        previous_unknowns=int(prior["unknowns"]),
                    )
                )
    diff.extend(dict(key=k, status="missing") for k in previous)
    return diff


def compare(case, step, ledger, prior):
    data = [d for d in ledger if d["case"] == case and d["step"] == step]
    iga, tet = (best(data, m) for m in ("IGA", TET))
    prev = best([d for d in prior if d["case"] == case and d["step"] == step], TET)
    return dict(
        case=case,
        step=step,
        iga_mJ=iga["strain_energy_mJ"],
        iga_grid=iga["grid"],
        iga_mm=iga["size_mm"],
        iga_dof=iga["unknowns"],
        tet_mJ=tet["strain_energy_mJ"],
        tet_grid=tet["grid"],
        tet_mm=tet["size_mm"],
        tet_dof=tet["unknowns"],
        difference_pct=100 * (iga["strain_energy_mJ"] / tet["strain_energy_mJ"] - 1),
        tet_change_from_original_pct=100
        * (tet["strain_energy_mJ"] / float(prev["strain_energy_mJ"]) - 1),
    )


def changes(data):
    groups = defaultdict(list)
    for d in data:
        groups[identity(d)[:4]].append(d)
    for (name, step, method, style), items in groups.items():
        solved = sorted(
            [d for d in items if d["status"] == "solved"], key=lambda d: d["size_mm"]
        )
        result = dict(
            case=name,
            step=step,
            method=method,
            grid=style,
            completed=len(solved),
            planned=len(items),
            fine_mm=None,
            coarser_mm=None,
            change_pct=None,
        )
        if solved:
            result["fine_mm"] = solved[0]["size_mm"]
        if len(solved) > 1:
            result.update(
                coarser_mm=solved[1]["size_mm"],
                change_pct=100
                * (solved[0]["strain_energy_mJ"] / solved[1]["strain_energy_mJ"] - 1),
            )
        yield result


def write_csv(path, records):
    with path.open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=False, parents=True)
    data, probe, checks = [], [], []
    with (HERE / "results.csv").open(newline="") as src:
        old = list(csv.DictReader(src))
    for path in case_files([]):
        iga, points, tet = read_checked(args.run, path)
        data.extend(map(entry, iga + tet))
        if path.stem == LUG:
            probe.extend(map(entry, points))
        for st in read(path)["steps"]:
            checks.append(compare(path.stem, st["name"], data, old))
    if (len(data), len(probe), len(checks)) != (128, 12, 10):
        raise ValueError("incomplete replay")
    diff = agreement(data, old)
    write_csv(args.out / "ledger.csv", data)
    write_csv(args.out / "lug-embedded.csv", probe)
    write_csv(args.out / "energy.csv", checks)
    write_csv(args.out / "increments.csv", list(changes(data)))
    drift = [r for r in checks if abs(r["tet_change_from_original_pct"]) > 0.5]
    dump(args.out / "changes.json", dict(records=diff, maximum_fem_drift=drift))
    for r in checks:
        print(r["case"], r["step"], "%+.4f%%" % r["difference_pct"])
    print("differences", diff, "FEM flags", drift)
    if drift or any(
        d["status"] != "skipped" or d["change"] != "not in original ledger"
        for d in diff
    ):
        raise SystemExit("inspect the changes in the report")


if __name__ == "__main__":
    main()
