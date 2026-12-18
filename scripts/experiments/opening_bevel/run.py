"""Frozen complete-body control. Call from an empty experiment directory with inputs."""

from hashlib import sha256
import json
from pathlib import Path
import subprocess
import time
import physical_thb as mech

ROOT = Path(__file__).resolve().parents[3]
KERNEL = ROOT / "target/release/examples/physical-grid-cells"
INPUT = "5d015001c7c793759af7dfc2015928326636c173af46ad803abe628a3251f57e"
JOB = "e9de39e88acfbf60987008463b3a9d47f82814e4629ec7d3d9c24bf985954f3f"
STATIONS = "fec7dc53edffb77e712a9f071acf61a74a16f7f8d3366a0de3876a906ded3028"


def require(file, digest):
    data = Path(file).read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"wrong revision: {file}")
    return data


def inputs():
    feature = json.loads(require("feature.json", INPUT))
    job = json.loads(require("job.json", JOB))
    audit = json.loads(Path("audit.json").read_text())
    if (
        not audit["definition_reproduces_body"]
        or audit["body_digest"] != feature["body_digest"]
    ):
        raise ValueError("inconsistent native replay")
    return feature["body"], job


def compute(body, job, spans, q):
    start = time.monotonic()
    cells, frame = mech.pg.prepare_grid(body, spans, job, 21, q, 0.001)
    marks = mech.sweep_markers(body, cells, job, frame)
    masks = mech.regions(frame, marks, 5)
    if len(masks) != 6:
        raise ValueError("expected five refinements")
    lay = mech.leaves(frame, masks)
    m, f, n = mech.integrate(body, cells, frame, lay, job, q, kernel=KERNEL)
    result = mech.compute(
        frame, masks, lay, job, m, f, n, q, 0.001, start, kernel=KERNEL
    )
    result.update(feature_sha256=INPUT, job_sha256=JOB)
    with open(f"q{q}.json", "x") as out:
        json.dump(result, out, allow_nan=False)


if __name__ == "__main__":
    body, job = inputs()
    raw = subprocess.check_output(
        [KERNEL, "feature.json", str(job["plan"]["max_cells"])]
    )
    spans = [json.loads(row) for row in raw.splitlines()]
    print(len(body["parents"]), "parents", len(spans), "cells", flush=True)
    Path("cells.json").write_text(json.dumps(spans))
    for q in (6, 8):
        compute(body, job, spans, q)
