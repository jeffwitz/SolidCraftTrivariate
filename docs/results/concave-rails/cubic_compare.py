"""Paired gates. Run in a disposable copy of the archived spacing directory."""

import csv, json, sys, shutil
from pathlib import Path
from cubic_run import stem, solve
from probe import run, varying
from mesh import digest

cases = ("step", "vary", "pocket", "boss")


def jobs(case):
    yield case, 12
    yield case, 8
    if case == "vary":
        yield case, 8, 6, 3
        yield case, 12, 9
    yield case, 16


def control(case):
    return case + "-p3-control"


def measure(case):
    for suffix in [".json", ".npz"]:
        shutil.copyfile(case + "-20-6-strip" + suffix, control(case) + suffix)
    names = [stem(*job) for job in jobs(case)]
    names.insert(1, control(case))
    if case == "vary":
        varying(names, "cubic")
    else:
        run(case, names, "cubic")


def read(path):
    return json.loads(Path(path + ".json").read_text())


def audit():
    rows = []
    failed = []
    for case in cases:
        stable = read(case + "-p3-ref-0.025")
        assert max(max(stable[k]) for k in ("tensor", "vm", "tangent")) < 1
        assert max(stable[k] for k in ("energy_pct", "displacement_pct")) < 0.5
        base = read(control(case))
        assert base["source"] == [
            digest(base["case"] + ext) for ext in (".body.json", ".step")
        ]
        for name in [control(case)] + [stem(*j) for j in jobs(case)]:
            cfg = read(name)
            assert cfg["source"] == base["source"] and cfg["residual"] < 1e-8
            stats = read(case + "-p3-reassembly") if name == control(case) else cfg
            assert stats["source"] == cfg["source"] and stats["free"] == cfg["free"]
            assert (
                abs(cfg["force"] - base["force"]) < 1e-5
                and abs(cfg["volume"] / base["volume"] - 1) < 1e-7
            )
            if name != control(case):
                assert (
                    max(map(abs, cfg["balance"])) < 1e-6
                    and max(map(abs, cfg["moment"])) < 1e-5
                )
            d = read(name + ".report")
            pair = [d[k] for k in ("tensor", "vm", "tangent")]
            ok = (
                all(p <= 2 and m <= 5 for p, m in pair)
                and max(d["energy_pct"], d["displacement_pct"]) <= 0.5
            )
            if name in (stem(case, 12), stem(case, 16)) and (
                not ok or cfg["free"] >= base["free"]
            ):
                failed.append(name)
            rows.append(
                [
                    name,
                    cfg["free"],
                    stats["nnz"],
                    stats["seconds"],
                    cfg["scaled_condition_estimate"],
                    d["energy_pct"],
                    d["displacement_pct"],
                    *(x for a in pair for x in a),
                    d["worst"]["distance_mm"],
                    d["worst"]["component"],
                    "within" if ok else "FAIL",
                ]
            )
            print(name, cfg["free"], round(d["tensor"][1], 4), rows[-1][-1])
    with open("cubic.csv", "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "case free nnz seconds scaled_condition_estimate energy_pct displacement_pct peak_pct max_pct vm_peak_pct vm_max_pct tangent_peak_pct tangent_max_pct depth_mm component sample_limits".split()
        )
        w.writerows(rows)
    if failed:
        raise SystemExit("Failed levels: " + str(failed))


if __name__ == "__main__":
    action = sys.argv[1]
    if action == "audit":
        audit()
    elif action in ("solve", "probe"):
        for case in sys.argv[2:] or cases:
            if action == "probe":
                measure(case)
            else:
                for job in jobs(case):
                    solve(*job)
    else:
        raise SystemExit("Expected solve, probe or audit")
