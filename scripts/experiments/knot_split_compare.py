"""Compare knot-split and binned physical Q2 volume moments (frozen protocol).

See docs/results/knot-split-quadrature-protocol.md. Writes one JSON file
per case with moment errors, point counts, timings and downstream solves.
"""

import argparse
import json
import subprocess
import time
from itertools import product
from pathlib import Path

import numpy as np

import knot_split_moments as ks
import physical_grid as pg


def refined_rule(c, frame, q, factor):
    """The current composite rule with every panel count multiplied."""
    deg = np.array(c["field_degrees"])
    net = np.array(c["field_xyz"])
    pts = ((net - frame["origin"]) @ frame["axes"] / frame["h"]).reshape(*(deg + 1), 3)
    rules = []
    for k in range(3):
        length = np.linalg.norm(np.diff(pts, axis=k), axis=-1).sum(axis=k).max()
        rules.append(pg.gauss(factor * max(1, int(np.ceil(length - 1e-9))), q))

    def blocks(rule):
        x, w = rule
        return [(x[i : i + 64], w[i : i + 64]) for i in range(0, len(x), 64)]

    for block in product(*map(blocks, rules)):
        yield pg.evaluate_rule(c, deg, net, block, None)


def binned(frame, cells, q, factor=1):
    original = pg.native_rule
    if factor != 1:
        pg.native_rule = lambda c, fr, qq, face=None: refined_rule(c, fr, qq, factor)
    try:
        return pg.moments(frame, cells, q)
    finally:
        pg.native_rule = original


def errors(m, ref, cell_volume, regions=None):
    out = dict(
        e_vol=float(np.abs(m[:, 0] - ref[:, 0]).max() / cell_volume),
        e_mom=float(np.abs(m - ref).max() / cell_volume),
        volume_mm3=float(m[:, 0].sum()),
    )
    for name, mask in (regions or {}).items():
        out[f"e_mom_{name}"] = float(np.abs(m[mask] - ref[mask]).max() / cell_volume) if mask.any() else 0.0
    return out


def region_masks(frame, cells):
    """Voxels touched by non-separable cells, and voxels touched only by separable ones."""
    split = [bool(ks.separable_axis(ks.grid_bernstein(c, frame))) for c in cells]
    general = pg.moments(frame, [c for c, s in zip(cells, split) if not s], 4)[0][:, 0] > 0
    separable = pg.moments(frame, [c for c, s in zip(cells, split) if s], 4)[0][:, 0] > 0
    return dict(general_touched=general, separable_only=separable & ~general)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--count", type=int, default=None)
    parser.add_argument("--certifier", default="target/release/examples/physical-grid-cells")
    parser.add_argument("--current", default="4,6,8,12,16")
    parser.add_argument("--split", default="2,3,4,6,8")
    parser.add_argument("--depths", default="8,12")
    parser.add_argument("--r2", default="8:10", help="factor:q pairs, comma separated")
    parser.add_argument("--threshold", type=float, default=0.01)
    parser.add_argument("--no-solve", action="store_true")
    parser.add_argument("--ramp", default="", help="post-hoc split orders with the sigmoidal slice rule")
    parser.add_argument("--cache", type=Path, default=None, help="directory of cached moment arrays")
    parser.add_argument("--only", default=None, help="compute only runs whose name contains this text")
    parser.add_argument("--solve", default=None, help="solve only runs named in this comma-separated list")
    args = parser.parse_args()

    rows = [
        json.loads(r)
        for r in subprocess.check_output(
            [args.certifier, args.folder / "feature.json"], text=True
        ).splitlines()
    ]
    body = json.loads((args.folder / "feature.json").read_text())["body"]
    job = json.loads((args.folder / "job.json").read_text())
    cells, frame = pg.prepare_grid(body, rows, job, args.count, 16, args.threshold)
    cell_volume = float(np.prod(frame["h"]))
    runs = {}

    def record(name, fn):
        slug = name.replace(" ", "_")
        if args.only is not None and args.only not in name:
            return
        if args.cache is not None and (args.cache / f"{slug}.npy").exists():
            meta = json.loads((args.cache / f"{slug}.json").read_text())
            runs[name] = dict(m=np.load(args.cache / f"{slug}.npy"), **meta)
            return
        start = time.monotonic()
        stats = {}
        m, points = fn(stats)
        runs[name] = dict(m=m, points=int(points), seconds=time.monotonic() - start, stats=stats)
        print(name, points, f"{m[:, 0].sum():.9f}", f"{runs[name]['seconds']:.1f}s", stats, flush=True)
        if args.cache is not None:
            args.cache.mkdir(parents=True, exist_ok=True)
            np.save(args.cache / f"{slug}.npy", m)
            meta = {k: v for k, v in runs[name].items() if k != "m"}
            (args.cache / f"{slug}.json").write_text(json.dumps(meta))

    record("R1 split q10 depth12", lambda st: ks.split_moments(frame, cells, 10, 12, st))
    for pair in filter(None, args.r2.split(",")):
        factor, q = map(int, pair.split(":"))
        record(f"R2 current x{factor} q{q}", lambda st, f=factor, qq=q: binned(frame, cells, qq, f))
    for q in map(int, args.current.split(",")):
        record(f"current q{q}", lambda st, qq=q: binned(frame, cells, qq))
    for q, depth in product(map(int, args.split.split(",")), map(int, args.depths.split(","))):
        record(f"split q{q} depth{depth}", lambda st, qq=q, dd=depth: ks.split_moments(frame, cells, qq, dd, st))
    for q in map(int, filter(None, args.ramp.split(","))):
        record(f"posthoc ramp q{q} depth12", lambda st, qq=q: ks.split_moments(frame, cells, qq, 12, st, ramp=True))
    if args.only is not None:
        return

    refs = {k: v["m"] for k, v in runs.items() if k.startswith("R")}
    r1 = runs["R1 split q10 depth12"]["m"]
    regions = region_masks(frame, cells)
    out = dict(
        case=str(args.folder),
        grid=dict(n=np.asarray(frame["n"]).tolist(), h=np.asarray(frame["h"]).tolist()),
        cell_volume_mm3=cell_volume,
        cells=len(cells),
        voxels=dict(total=int(len(r1)), **{k: int(v.sum()) for k, v in regions.items()}),
        reference_agreement={
            k: errors(v, r1, cell_volume, regions) for k, v in refs.items() if k != "R1 split q10 depth12"
        },
        runs={},
    )
    good_ref = pg.extension(frame, r1, args.threshold)[1]
    for name, run in runs.items():
        entry = dict(points=run["points"], seconds=run["seconds"], stats=run["stats"])
        entry["errors"] = {k: errors(run["m"], ref, cell_volume, regions) for k, ref in refs.items()}
        entry["strong_set_equal_to_R1"] = bool(
            np.array_equal(pg.extension(frame, run["m"], args.threshold)[1], good_ref)
        )
        out["runs"][name] = entry

    if not args.no_solve:
        solves = {}
        wanted = None if args.solve is None else set(args.solve.split(",")) | {"R1 split q10 depth12"}
        for name, run in runs.items():
            if wanted is not None and name not in wanted:
                continue
            fixed = run["m"]
            same = next((k for k in solves if np.array_equal(runs[k]["m"], fixed)), None)
            if same is not None:
                solves[name] = solves[same]
                continue
            start = time.monotonic()
            result = pg.solve(
                body, rows, job, args.count, 16, args.threshold,
                volume_rule=lambda fr, cl, q, mm=fixed: (mm, 0),
            )
            print("solve", name, f"{time.monotonic() - start:.1f}s", result["strain_energy_n_mm"], flush=True)
            solves[name] = result
        ref = solves["R1 split q10 depth12"]
        uref = np.asarray(ref["coefficients"])
        out["solved_runs"] = sorted(solves)
        for name, res in solves.items():
            u = np.asarray(res["coefficients"])
            out["runs"][name]["solve"] = dict(
                free_dofs=res["free_dofs"],
                strain_energy_n_mm=res["strain_energy_n_mm"],
                energy_rel_to_R1=res["strain_energy_n_mm"] / ref["strain_energy_n_mm"] - 1,
                max_coefficient_rel_to_R1=float(np.abs(u - uref).max() / np.abs(uref).max()),
                relative_residual=res["relative_residual"],
            )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=1, allow_nan=False))


if __name__ == "__main__":
    main()
