"""Automatic local rail enrichment for unrefined desktop studies."""

import json
import os
from pathlib import Path
import subprocess
import sys

from solve_rail_network import check_supports
from prepare_rail_network import prepare
from check_network_faces import audit


def main(study, out, worker):
    env = {k: v for k, v in os.environ.items() if not k.startswith("SCT_")}

    def run(**options):
        subprocess.run(
            [
                worker,
                "--exact",
                "mechanical_job::polynomial::local_weight_probe::local_weight_solve",
                "--ignored",
                "--nocapture",
            ],
            env=dict(env, SCT_STUDY=str(study), **options),
            check=True,
        )

    layout = out / "layout.json"
    run(SCT_PREPARE=layout)
    space = json.loads(layout.read_bytes())
    body = json.loads((study / "feature.json").read_bytes())["body"]
    try:
        layers, rows, _ = prepare(body, space)
        check_supports(body, space, rows, json.loads((study / "job.json").read_bytes()))
    except (ValueError, ArithmeticError) as error:
        print("Rail enrichment inapplicable:", error)
        return 2

    for name, entries in [
        ("layers", layers),
        ("network", ((i, *r) for i, r in rows.items())),
    ]:
        with (out / name).open("x") as stream:
            for entry in entries:
                print(*entry, file=stream)
    run(
        SCT_NETWORK=out / "network",
        SCT_LAYER=out / "layers",
        SCT_OUTPUT=out / "net.json",
    )
    result = json.loads((out / "net.json").read_bytes())
    if result["c1_cell_pairs"] != space["c1_cell_pairs"]:
        raise ValueError("continuity changed")
    for i, (c, ref) in enumerate(
        zip(result["sampled_cells"], space["sampled_cells"], strict=True)
    ):
        if any(
            c[k] != ref[k]
            for k in ("native_parent_id", "domain", "rails", "probe_weights")
        ):
            raise ValueError("analysis layout changed")
    result["rail_audit"] = audit(body, result, rows)
    for i, c in enumerate(result["sampled_cells"]):
        c["field_weights"] = c.pop("probe_weights")
        if i in rows:
            c["rail_coefficients"] = [float(x) for x in rows[i]]
    (out / "result.json").write_text(json.dumps(result, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main(*map(Path, sys.argv[1:])))
