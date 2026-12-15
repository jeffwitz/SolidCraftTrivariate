"""Verify the automatic hierarchy after the final solve, holding its extension fixed."""

from pathlib import Path
import hashlib
import json
from time import monotonic
import sys
import numpy as np
from compare import relative
import physical_thb as mech
import physical_hierarchy as hi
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

    assert ref["order"] == 16 and ref["thb_requested_levels"] == 5
    assert ref["thb_adaptivity"]["budget"] == 90000
    if ref["thb_adaptivity"]["seed"] == "sweep":
        mech.sweep_markers(body, cells, job, frame)
    for key in frame:
        np.testing.assert_array_equal(frame[key], ref["frame"][key])
    masks = hi.unpack(frame["n"], ref)
    lay = hi.leaves(masks)
    results = {"pilot": ref["thb_adaptivity"]}
    M, F, _ = mech.integrate(body, cells, frame, lay, job, 16)
    transforms, sites = hi.transform(frame, masks, lay)
    ratio, loads = mech.support(frame, M, F, transforms, lay["scales"])
    extension = mech.constraints(sites, ratio, loads, ref["threshold"])
    assert extension.shape[1] * 3 == ref["free_dofs"]
    results["automatic"], v = inspect(ref, job, source, output / "automatic")
    start = monotonic()
    M, F, n = mech.integrate(body, cells, frame, lay, job, 10)
    alt = mech.compute(
        frame,
        masks,
        lay,
        job,
        M,
        F,
        n,
        10,
        ref["threshold"],
        start,
        fixed_extension=extension,
    )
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
        results[k]["passed"] for k in ("automatic", "fixed10", "fixed_integration")
    )
    (output / "comparison.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
    if not results["passed"]:
        raise SystemExit("THB comparison failed")


if __name__ == "__main__":
    study(*map(Path, sys.argv[1:]))
