"""Paired grid replay in a disposable copy with the two public snapshot archives."""

from pathlib import Path
import csv, json, zipfile, sys, hashlib
import numpy as np
import loaded, boss_transfer, probe
from mesh import digest

CASES = ("step", "vary", "pocket", "boss")
EXPECTED = {
    "step": (108950, 3.1433654468876564, 0.027762986546753243, 0.10763809517729414),
    "vary": (108950, 2.962732757893486, 0.028229601936979876, 0.10963815184645802),
    "pocket": (111190, 2.9739440426941837, 0.031453378503232265, 0.0832948481932724),
}


def prepare(folder):
    def archive(prefix, expected):
        p = Path(folder) / (prefix + "-20261226.zip")
        assert hashlib.sha256(p.read_bytes()).hexdigest() == expected
        return zipfile.ZipFile(p)

    with archive(
        "Marche-Poche-IGA",
        "6699eea22b66fa71bdc90cf53d1a7d7e6457f5564247587fe6a566d6a333033a",
    ) as z:
        for path in z.namelist():
            name = Path(path).name
            if name in (
                "step.step",
                "step.body.json",
                "pocket.step",
                "pocket.body.json",
            ) or (
                name.startswith(("step-", "vary-", "pocket-"))
                and (
                    "-fem-" in name
                    or name.endswith(("-36-6.json", "-36-6.npz"))
                    or name in ("pocket-12-6.npz", "pocket-12-6.json")
                )
            ):
                Path(name).write_bytes(z.read(path))
    with archive(
        "Rainure-et-pied-IGA",
        "4aeb8441acd694eb93e81db7973e498a1c6b0490b85f8aef23aaee31a99a7a63",
    ) as z:
        for path in z.namelist():
            name = Path(path).name
            if name in ("boss.body.json", "boss.step"):
                Path(name).write_bytes(z.read(path))
            if name.startswith("fem-") and name.endswith((".npz", ".json")):
                Path("boss-" + name).write_bytes(z.read(path))
        stem = "Pied-IGA/sector-6-0-2-6-local36-graded"
        cfg = json.loads(z.read(stem + ".json"))
        cfg.update(case="boss", free=cfg["unknowns"])
        Path("boss-36-6.json").write_text(json.dumps(cfg, indent=2))
        Path("boss-36-6.npz").write_bytes(z.read(stem + ".npz"))


def runs(c):
    return [
        c + "-" + s
        for s in (
            ["36-6", "16-6", "20-6", "20-6-strip"] + (["20-9"] if c == "step" else [])
        )
    ]


def audit():
    def read(n):
        return json.loads(Path(n + ".json").read_text())

    rows = []
    fails = []
    for c in CASES:
        stable = read(c + "-ref-0.025")
        assert max(max(stable[k]) for k in ("tensor", "vm", "tangent")) < 1
        assert max(stable[k] for k in ("energy_pct", "displacement_pct")) < 0.5
        old = read(c + "-36-6")
        for stem in runs(c):
            cfg = read(stem)
            d = read(stem + ".report")
            if cfg.get("trial"):
                assert cfg["source"] == [
                    digest(cfg["case"] + s) for s in (".body.json", ".step")
                ]
            assert (
                cfg["residual"] < 1e-8 and abs(cfg["volume"] / old["volume"] - 1) < 1e-7
            )
            assert abs(cfg["force"] - old["force"]) < 1e-5
            pair = [d["tensor"], d["vm"], d["tangent"]]
            e, u = d["energy_pct"], d["displacement_pct"]
            ok = max(e, u) <= 0.5 and all(p <= 2 and m <= 5 for p, m in pair)
            if stem == c + "-20-6":
                if not ok or cfg["free"] >= old["free"]:
                    fails.append(stem)
                if c in EXPECTED:
                    assert cfg["free"] == EXPECTED[c][0]
            delta = ""
            if stem.endswith("-strip") and c in EXPECTED:
                count, local, E, U = EXPECTED[c]
                assert cfg["free"] == count
                delta = max(abs(d["tensor"][1] - local), abs(e - E), abs(u - U))
            rows.append(
                [
                    stem,
                    cfg["free"],
                    old["free"] / cfg["free"],
                    cfg.get("scaled_condition_estimate", ""),
                    e,
                    u,
                    *np.array(pair).flatten(),
                    d["by_group"][0],
                    d["by_group"][2],
                    d.get("opposite_at_worst_pct", ""),
                    d["worst"]["distance_mm"],
                    delta,
                    "within" if ok else "FAIL",
                ]
            )
            print(stem, cfg["free"], round(d["tensor"][1], 4), rows[-1][-1], delta)
    with open("spacing.csv", "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "case unknowns reduction_factor condition energy_pct displacement_pct peak_pct max_pct vm_peak_pct vm_max_pct tangent_peak_pct tangent_max_pct arc_pct neighbour_max_pct neighbour_at_worst_pct depth_mm diagnostic_delta_points sample_limits".split()
        )
        w.writerows(rows)
    if fails:
        raise SystemExit("Failed candidate: " + str(fails))


if __name__ == "__main__":
    action = sys.argv[1]
    if action == "prepare":
        prepare(sys.argv[2])
    elif action == "solve":
        for trial in (True, "strip"):
            for c in CASES:
                for m in (16, 20) if trial is True else (20,):
                    if c == "boss":
                        boss_transfer.sector(m, trial)
                    else:
                        loaded.solve(c, m, 6, trial)
        loaded.solve("step", 20, 9, True)
    elif action == "probe":
        for c in CASES:
            if c == "vary":
                probe.varying(runs(c), True)
            else:
                probe.run(c, runs(c), True)
    elif action == "audit":
        audit()
    else:
        raise SystemExit("Expected prepare, solve, probe or audit")
