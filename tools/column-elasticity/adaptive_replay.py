"""Cross-check Rust fields using the public paired arrays of the partial-wall study."""

import argparse
import json
from pathlib import Path
import subprocess
import numpy as np


def probe(solver, root, case, option, h):
    src = root / (case + ".body.json")
    with np.load(root / (case + "-q2.npz")) as q:
        points = q["P"]
        requests = [
            item
            for p, r in zip(points, q["coords"], strict=True)
            for item in ("--at", *r, str(p[2]))
        ]
    result = subprocess.run(
        [solver, option, *requests, str(h), src], text=True, capture_output=True
    )
    records = []
    for line in result.stderr.splitlines():
        if line.startswith("sample "):
            records.append(json.loads("[" + line[7:].replace("] [", "], [") + "]"))
        else:
            print(line, flush=True)
    result.check_returncode()
    p, u, s = map(np.array, zip(*records))
    np.testing.assert_allclose(p, points, atol=1e-8, rtol=0.0)
    values = {"U": u, "S": s.reshape(-1, 3, 3)}
    if option == "--cubic":
        with np.load(root / (case + "-c" + str(h) + ".npz")) as prior:
            for key, value in values.items():
                assert np.linalg.norm(value - prior[key]) < 1e-8 * np.linalg.norm(
                    prior[key]
                )
    with np.load(root / (case + "-tet2.npz")) as ref:
        errors = [
            100 * np.linalg.norm(value - ref[k]) / np.linalg.norm(ref[k])
            for k, value in values.items()
        ]
    print(option, h, result.stdout.strip(), *errors, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("solver", type=Path)
    cli.add_argument("root", type=Path)
    args = cli.parse_args()
    for case in ("08_plate_boss_cut_by_step", "13_two_stacked_bosses"):
        for option, h in [("--cubic", 6), ("--cubic", 4), ("--adaptive", 6)]:
            probe(args.solver, args.root, case, option, h)
