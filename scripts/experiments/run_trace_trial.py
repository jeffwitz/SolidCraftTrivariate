"""From a desktop study with a rail solution to an experimental h trial."""

import argparse
from pathlib import Path
import os, subprocess
from trace_refine import prepare
from trace_jets import prepare as jets
from trace_check import check
from trace_solve import solve
import json


def run(study, out, count, floating, vtu=False):
    # Rebuild the layer data from the audited desktop solution layout.
    from prepare_rail_network import prepare as certify
    from solve_rail_network import check_supports
    from tempfile import TemporaryDirectory

    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        raise FileExistsError(out)
    with TemporaryDirectory(dir=out.parent) as tmp:
        tmp = Path(tmp)
        for f in ("feature.json", "job.json"):
            (tmp / f).write_bytes((study / f).read_bytes())
        body = json.loads((tmp / "feature.json").read_bytes())["body"]
        data = json.loads((study / "solution/result.json").read_bytes())
        layers, rows, _ = certify(body, data)
        check_supports(body, data, rows, json.loads((tmp / "job.json").read_bytes()))
        for c in data["sampled_cells"]:
            c["field_weights"] = c.pop("probe_weights")
        (tmp / "result.json").write_text(json.dumps(data))
        for name, entries in (
            ("layers", layers),
            ("network", ((i, *v) for i, v in rows.items())),
        ):
            with (tmp / name).open("x") as stream:
                for entry in entries:
                    print(*entry, file=stream)
        prepare(tmp, out, count)
    env = {k: v for k, v in os.environ.items() if not k.startswith("SCT_")}
    env.update(
        SCT_STUDY=str(out),
        SCT_LAYER=str(out / "layers"),
        SCT_NETWORK=str(out / "network"),
        SCT_OUTPUT=str(out / "raw.json"),
        SCT_TRACE_OPERATOR="1",
        SCT_TRACE_CUTS=str(out / "cuts"),
    )
    if floating:
        env["SCT_TRACE_FLOAT"] = "1"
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
        env=env,
        check=True,
    )
    jets(out, body)
    solve(out, "auto")
    check(out, "auto")
    if vtu:
        from native_result_view import export_result

        with TemporaryDirectory(dir=out) as tmp:
            (Path(tmp) / "result.json").hardlink_to(out / "auto.json")
            export_result(
                tmp,
                out / "feature.json",
                out / "job.json",
                "rust",
                output_path=out / "auto.vtu",
            )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--splits", type=int, default=0)
    cli.add_argument("--float", action="store_true")
    cli.add_argument("--vtu", action="store_true")
    args = cli.parse_args()
    run(args.study, args.output.resolve(), args.splits, args.float, args.vtu)
