"""Audit stored solutions. Coarse and quadrature controls stay in the table."""

from pathlib import Path
import csv, json
import numpy as np
from mesh import digest


def read(stem):
    return json.loads(Path(stem + ".json").read_text())


def local(d):
    return np.array([d[k] for k in ("tensor", "vm", "tangent")])


def global_errors(d):
    return [d["energy_pct"], d["displacement_pct"]]


def check_slot():
    for r in (1, 2, 3):
        seq = [read(f"controls/slot-R{r}-{k}-1-{k}-6-2") for k in (1, 2, 4)]
        assert all(s["rank"] == 2 * s["nodes"] and s["residual"] < 1e-8 for s in seq)
        a, b, c = [s["L2_pct"] for s in seq]
        assert a > b > c and c < 0.5
    for k in (1, 2):
        a, b, c = [
            read(f"controls/slot-R2-{k}-1-{k}-6-{m}")["near_pct"] for m in range(3)
        ]
        assert a["1e-06"][0] > 50 * a["0.0001"][0]
        assert c["1e-06"][0] < b["1e-06"][0] < a["1e-06"][0]
    print("Slot controls reproduced")


def check():
    check_slot()
    rows = []
    fails = []
    jac = read("jacobians")
    for c in ("step", "pocket"):
        ids = lambda name: [p["id"] for p in read(name + ".body")["parents"]]
        assert ids(c) == ids(c + "-sharp")
        assert sum(a["zero_rail"] for a in jac[c]) == dict(step=2, pocket=8)[c]
    for c in ("step", "pocket", "vary"):
        ref = read(c + "-ref-0.025")
        stable = local(ref).max() < 1 and max(global_errors(ref)) < 0.5
        jumps = []
        case = "step" if c == "vary" else c
        for k, q in ((12, 6), (12, 9), (24, 6), (36, 6)):
            stem = f"{c}-{k}-{q}"
            cfg = read(stem)
            d = read(stem + ".report")
            assert cfg["source"] == [digest(case + s) for s in (".body.json", ".step")]
            assert cfg["residual"] < 1.0e-8 and cfg["scalar_rows"] == 2 * cfg["rail"]
            assert (
                np.max(np.abs(cfg["balance"])) < 1e-6
                and np.max(np.abs(cfg["moment"])) < 1e-5
            )
            assert abs(cfg["volume"] / read(case + "-fem-0.0125")["volume"] - 1) < 1e-7
            assert abs(cfg["force"] + (125 * np.pi if case == "pocket" else 50)) < 1e-4
            limits = local(d)
            if q == 6:
                contact = read(stem + ".limits")
                assert contact["within_strip_pct"] < 1e-5
                jump = contact["across_pieces_pct"]
                jumps.append(jump)
            else:
                jump = ""
            ok = bool(np.all(limits <= [2.0, 5.0]) and max(global_errors(d)) <= 0.5)
            status = ("within" if ok else "FAIL") if stable else "indeterminate"
            if k == 36 and status != "within":
                fails.append(c)
            print(stem, round(d["tensor"][1], 4), status)
            rows.append(
                [
                    stem,
                    cfg["cells"],
                    cfg["free"],
                    *global_errors(d),
                    *limits.flatten(),
                    d["first5_tensor_pct"],
                    *d["ends_pct"],
                    jump,
                    d["worst"]["component"],
                    d["worst"]["distance_mm"],
                    cfg["scaled_condition_estimate"],
                    status,
                ]
            )
        assert jumps[0] > jumps[1] > jumps[2]
    with open("summary.csv", "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "run cells unknowns energy_pct displacement_pct tensor_peak_pct tensor_max_pct vm_peak_pct vm_max_pct tangent_peak_pct tangent_max_pct first5_pct end1_pct end2_pct contact_jump_pct component distance_mm condition_estimate sample_limits".split()
        )
        w.writerows(rows)
    if fails:
        raise SystemExit(f"Unresolved or failed fine levels {fails}")


if __name__ == "__main__":
    check()
