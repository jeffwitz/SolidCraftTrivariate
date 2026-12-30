"""Public-point comparison. Work in global Cartesian components before taking invariants."""

from collections import defaultdict
import math
import argparse
from pathlib import Path
import numpy as np

from ledger import TET, case_files, read
from stress import tensor, principal, vm
from summarise import read_checked, entry, write_csv


def superpose(rows):
    by_name = {r["step"]: r for r in rows}
    if set(by_name) != {"SYM", "ANTI"} or len(rows) != 2:
        raise ValueError("the two load cases are required on one grid")
    combined = []
    for a, b in zip(by_name["SYM"]["points"], by_name["ANTI"]["points"], strict=True):
        if a["at"] != b["at"]:
            raise ValueError("lug superposition at different stations")
        combined.append(
            {
                "at": a["at"],
                "displacement": np.add(a["displacement"], b["displacement"]),
                "stress": np.add(a["stress"], b["stress"]),
            }
        )
    return combined


def lug(iga, tet):
    groups = defaultdict(list)
    for row in iga + tet:
        e = entry(row)
        groups[e["method"], e["grid"], e["size_mm"]].append(row)
    for (solver, grid, h), pair in groups.items():
        if not all("energy" in d for d in pair):
            continue
        sums = superpose(pair)
        # Compare both stations at the bore's lowest generatrix (skin
        # and middle of the thickness). Keep every sample of both curves.
        vmises = vm(tensor([r["stress"] for r in sums]))
        for point, mises in zip(sums, vmises, strict=True):
            x, y, z = point["at"]
            yield dict(
                method=solver,
                grid=grid,
                size_mm=h,
                x=x,
                y=y,
                z=z,
                angle_deg=round(math.degrees(math.atan2(-y, x - 100)), 7),
                ux=point["displacement"][0],
                uy=point["displacement"][1],
                uz=point["displacement"][2],
                vm_MPa=mises,
            )


def shaft(iga, tet):
    for row in iga + tet:
        if "energy" not in row:
            continue
        t = tensor([p["stress"] for p in row["points"]])
        e = entry(row)
        for j, (p, peak, mises) in enumerate(
            zip(row["points"], principal(t), vm(t), strict=True)
        ):
            x, y, z = p["at"]
            theta = round(math.degrees(math.atan2(105 - z, 30 - x)), 6)
            if y != 0 or theta != 5 * (j + 1):
                raise ValueError("unexpected shaft station")
            yield dict(
                method=e["method"],
                grid=e["grid"],
                size_mm=e["size_mm"],
                unknowns=row["unknowns"],
                angle_deg=theta,
                principal_MPa=peak,
                vm_MPa=mises,
            )


def forces(rows, case):
    # Independent projected areas in mm^2 on the three pressure examples.
    pressure = {
        "abaqus_lug": (0, -25 * 30 * 20, 0),
        "hexme_bridge": (-10 * 5 * 10, 0, 0),
        "calculix_stepped_shaft": (0, 0, 100 * math.pi * (25**2 - 10**2)),
    }
    for row in rows:
        if "energy" not in row:
            continue
        targets = next(s["loads"] for s in case["steps"] if s["name"] == row["step"])
        if case["name"] in pressure:
            target = pressure[case["name"]]
        else:
            target = np.sum([p["force"] for p in targets], axis=0)
        err = math.dist(target, row["force"])
        balance = math.dist(target, np.negative(row["reaction"]))
        if max(err, balance) > 1.0e-6 * max(1.0, math.hypot(*target)):
            raise ValueError(
                f"{row['case']}: pressure or force on unexpected geometry, {target}, {row['force']}"
            )
        yield dict(
            case=case["name"],
            step=row["step"],
            grid=entry(row)["grid"],
            size_mm=row["spacing"],
            fx=target[0],
            fy=target[1],
            fz=target[2],
            force_error_N=err,
            reaction_error_N=balance,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    checks = []
    for path in case_files([]):

        iga, tet, _ = read_checked(args.run, path)
        checks.extend(forces(iga, read(path)))
        if path.stem not in ("abaqus_lug", "calculix_stepped_shaft"):
            continue
        is_lug = path.stem == "abaqus_lug"
        generate = lug if is_lug else shaft
        data = list(generate(iga, tet))
        write_csv(args.out / ("bore.csv" if is_lug else "fillet.csv"), data)
        for solver in ["IGA", TET]:
            for family in set(d["grid"] for d in data if d["method"] == solver):
                matches = [
                    d for d in data if d["method"] == solver and d["grid"] == family
                ]
                size = min(d["size_mm"] for d in matches)
                best = [d for d in matches if d["size_mm"] == size]
                if is_lug:
                    disp = [d["uy"] for d in best if d["angle_deg"] == 90]
                    print(
                        solver,
                        family,
                        size,
                        "bottom uy",
                        disp,
                        "vm",
                        max(d["vm_MPa"] for d in best),
                    )
                else:
                    print(
                        solver,
                        family,
                        size,
                        "5-45 deg",
                        *[round(d["principal_MPa"], 2) for d in best],
                    )
    write_csv(args.out / "loads.csv", checks)


if __name__ == "__main__":
    main()
