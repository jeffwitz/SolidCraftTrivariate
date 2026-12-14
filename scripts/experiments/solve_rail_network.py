"""Experimental native solve from feature.json and job.json alone."""

import argparse
import json
import os
from pathlib import Path
import subprocess
from prepare_rail_network import prepare
from check_network_faces import audit
from rail_summary import summary


def check_supports(body, space, rows, job):
    # The lift has a nonzero trace on each side a=0. Clamping only
    # its nodes would not impose zero displacement on the entire side.
    affected = set()
    for i in rows:
        c = space["sampled_cells"][i]
        for (axis, side), _ in c["rails"]:
            affected.add((c["native_parent_id"], axis, side))
    forbidden = {
        entry["feature"]
        for entry in body["boundary_regions"]
        for face in [entry["region"]]
        if (face["parent"], face["axis"], face["upper"]) in affected
    }
    for support in job["supports"]:
        if support["select"].get("feature", "*") in forbidden | {"*"}:
            raise ValueError("support may overlap lifted side")


def solve(study, destination):
    study = study.resolve()
    out = destination.resolve()
    out.mkdir(parents=True, exist_ok=False)
    env = {k: v for k, v in os.environ.items() if not k.startswith("SCT_")}
    env["SCT_STUDY"] = str(study)

    def run(**extras):
        subprocess.run(
            [
                "cargo",
                "test",
                "--profile",
                "iter",
                "--lib",
                "local_weight_solve",
                "--",
                "--ignored",
                "--nocapture",
            ],
            cwd=Path(__file__).resolve().parents[2],
            env={**env, **{k: str(v) for k, v in extras.items()}},
            check=True,
        )

    layout = out / "layout.json"
    run(SCT_PREPARE=layout)
    body = json.loads((study / "feature.json").read_text())["body"]
    space = json.loads(layout.read_text())
    layers, rows, report = prepare(body, space)
    check_supports(body, space, rows, json.loads((study / "job.json").read_text()))
    with (out / "rows").open("x") as f:
        for row in layers:
            print(*row, file=f)
    with (out / "network").open("x") as f:
        for i, data in rows.items():
            print(i, *data, file=f)
    result = out / "net.json"
    run(SCT_NETWORK=out / "network", SCT_LAYER=out / "rows", SCT_OUTPUT=result)
    solution = json.loads(result.read_text())
    if solution["c1_cell_pairs"] != space["c1_cell_pairs"]:
        raise ValueError("continuity changed")
    for x, y in zip(space["sampled_cells"], solution["sampled_cells"], strict=True):
        if any(
            x[k] != y[k]
            for k in ("rails", "native_parent_id", "domain", "probe_weights")
        ):
            raise ValueError("incompatible analysis layout")
    report.update(audit(body, solution, rows))
    (out / "audit.json").write_text(json.dumps(report, allow_nan=False))
    (out / "stress-samples.json").write_text(
        json.dumps(summary(study, result), allow_nan=False, indent=2)
    )
    print(report)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study", type=Path)
    cli.add_argument("destination", type=Path)
    solve(**vars(cli.parse_args()))
