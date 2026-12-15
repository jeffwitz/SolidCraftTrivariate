"""Paired quadrature test with a frozen extension and the full depth sequence."""

from pathlib import Path
import hashlib
import json
from time import monotonic
import sys
import numpy as np
from compare import relative
import physical_thb as mech
from thb import inspect


def study(folder, source, output):
    output.mkdir(exist_ok=True, parents=True)
    ref = json.loads((folder / "result.json").read_text())
    for name in ("feature", "job"):
        assert (
            hashlib.sha256((folder / (name + ".json")).read_bytes()).hexdigest()
            == ref["inputs"][name]
        )
    body = json.loads((folder / "feature.json").read_text())["body"]
    job = json.loads((folder / "job.json").read_text())
    cells, frame = mech.pg.prepare_grid(
        body, ref["sampled_cells"], job, None, 16, 0.001
    )
    marks = mech.sweep_markers(body, cells, job, frame)
    assert ref["order"] == 16 and ref["thb_requested_levels"] == 5
    results = {}
    for depth in (2, 3, 4, 5):
        masks = mech.regions(frame, marks, depth)
        lay = mech.leaves(frame, masks)

        def run(q, **kwargs):
            start = monotonic()
            M, F, n = mech.integrate(body, cells, frame, lay, job, q)
            solution = mech.compute(
                frame, masks, lay, job, M, F, n, q, 0.001, start, **kwargs
            )
            return solution, M, F

        for q in [6] if depth < 5 else [6, 8, 10]:
            sol, _, _ = run(q)
            key = f"h{depth}q{q}"
            results[key], _ = inspect(sol, job, source, output / key)

    # Rebuild the extension determined by the actual command-line run.
    sol, M, F = run(16)
    assert sol["thb"] == ref["thb"] and sol["free_dofs"] == ref["free_dofs"]
    np.testing.assert_allclose(
        sol["coefficients"], ref["coefficients"], atol=1.0e-10, rtol=1.0e-8
    )
    transforms, sites = mech.transform(frame, masks, lay)
    ratio, loads = mech.support(frame, M, F, transforms)
    extension = mech.constraints(sites, ratio, loads, ref["threshold"])
    results["h5q16"], v = inspect(ref, job, source, output / "h5q16")
    alt, _, _ = run(10, fixed_extension=extension)
    assert alt["free_dofs"] == ref["free_dofs"] and alt["thb"] == ref["thb"]
    results["fixed10"], w = inspect(alt, job, source, output / "fixed10")
    changes = [relative(a, b) for a, b in zip(v.reshape(4, -1), w.reshape(4, -1))]
    change = abs(alt["strain_energy_n_mm"] / ref["strain_energy_n_mm"] - 1)
    results["fixed_integration"] = dict(
        relative_energy=change,
        l2=changes,
        passed=bool(max(changes) < 0.02 and change < 0.002),
    )
    results["passed"] = all(
        results[k]["passed"] for k in ("h5q16", "fixed10", "fixed_integration")
    )
    (output / "comparison.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
    if not results["passed"]:
        raise SystemExit("THB comparison failed")


if __name__ == "__main__":
    study(*map(Path, sys.argv[1:]))
