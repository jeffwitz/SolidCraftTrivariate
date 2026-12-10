"""Reproduce the two independent SciPy references in the polynomial Q2 space."""

import argparse
import json
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.sparse import save_npz

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/experiments/compact_fillet"))
import solve_fillet
from fields import write as write_vtu

FEATURES = {
    "sharp": ROOT / "tests/regressions/pocket_source_domain/compact.json",
    "fillet": ROOT / "docs/reviews/compact-pocket-fillet-rails/native-feature.json",
}
JOB = ROOT / "docs/reviews/compact-pocket-singular/history-job.json"


def reference(case, rule, order, out):
    out.mkdir(parents=True, exist_ok=True)
    job = json.loads(JOB.read_bytes())
    job["order"] = order
    jobfile = out / "job.json"
    jobfile.write_text(json.dumps(job, indent=2) + "\n")
    solve = solve_fillet.solve_dirichlet

    def capture(K, f, fixed, values):
        save_npz(out / "stiffness.npz", K)
        np.save(out / "fixed.npy", fixed)
        return solve(K, f, fixed, values)

    # Record the independently assembled full, unconstrained matrix at the
    # solver boundary. The original integrator and solve remain unchanged.
    with patch.object(solve_fillet, "solve_dirichlet", capture):
        solve_fillet.run(
            FEATURES[case], jobfile, order, "duffy" if rule == "auto" else "tensor", out
        )
    if rule == "auto" and order == 16:
        write_vtu(FEATURES[case], jobfile, out / "fields.npz", out / "scipy.vtu", 4)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    for case in FEATURES:
        for rule, orders in [("auto", [8, 12, 16]), ("tensor", [8, 12])]:
            for q in orders:
                reference(case, rule, q, args.out / f"{case}-{rule}-{q}")
