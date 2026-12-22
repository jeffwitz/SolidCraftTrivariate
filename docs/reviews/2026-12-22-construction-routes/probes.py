"""Read-only migration witnesses, not a coverage or performance campaign."""

import argparse
from decimal import Decimal
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from inventory import ROOT, replay


def inputs(bends):
    if bends:
        plate = json.loads((ROOT / "docs/results/general-sweeps/plate.recipe.json").read_text())
        section = plate["law"]["section"]
        for name, half_tan in [("wide", [404026225835, 1000000000000]), ("short", [2, 5])]:
            steps = [
                dict(kind="line", length=22),
                dict(kind="arc", normal=[-1, 0], radius=40, half_tan=1),
                dict(kind="line", length=24),
                dict(kind="arc", normal=[0, -1], radius=50, half_tan=half_tan),
                dict(kind="line", length=26),
            ]
            plate["law"] = dict(kind="sweep", section=section, steps=steps, closed=False)
            yield name, json.dumps(plate, separators=(",", ":"))
        return
    for source, recipe, _ in replay.inventory()[0]:
        if recipe["family"] != "sketch_layers_v2":
            continue
        # Keep the original literals. The sole embedded witness in this snapshot
        # is a top-level array entry; verify that no decimal was rounded.
        path, _, index = source.partition("[")
        raw = (ROOT / path).read_text().strip()
        if index:
            item = json.loads(raw, parse_float=Decimal)[int(index.rstrip("]"))]["recipe"]
            raw = json.dumps(recipe)
            if json.loads(raw, parse_float=Decimal) != item:
                raise ValueError(f"not a lossless section: {source}")
        height = json.loads(raw, parse_float=Decimal)["height_mm"]
        yield (
            source,
            (
                '{"schema":"station_solid_v1","frame":null,"law":{"kind":"extrusion",'
                '"length":' + str(height) + ',"section":' + raw + "}}"
            ),
        )


def probe(cli, design, tmp, reopen):
    src, model, step = (tmp / name for name in ("input.json", "output.json", "output.step"))
    src.write_text(design + "\n")
    model.write_bytes(b"preserve on refusal\n")
    run = subprocess.run([cli, "compile-station-solid", src, model], stdout=subprocess.PIPE)
    result = json.loads(run.stdout)
    if run.returncode:
        if (
            run.returncode != 1
            or result.get("status") != "error"
            or model.read_bytes() != b"preserve on refusal\n"
        ):
            raise RuntimeError("unexpected process failure or overwritten output")
        return "refused, preserved: " + result["reason"]
    saved = json.loads(model.read_bytes(), parse_float=Decimal)
    if saved["section"]["base"] != json.loads(design, parse_float=Decimal):
        raise ValueError("persisted definition differs from input")
    cert = result["certificate"]
    if reopen:
        audit = json.loads(subprocess.check_output([cli, "audit-native-feature", model, step]))
        if audit["definition_reproduces_body"] is not True or not step.stat().st_size:
            raise ValueError("body replay or STEP generation failed")
    return " ".join(cert[k] for k in ("geometry", "map", "condition", "method", "analysis"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cli", type=Path)
    parser.add_argument(
        "--bends", action="store_true", help="two separate path probes, compile only"
    )
    args = parser.parse_args()
    for key, design in inputs(args.bends):
        with TemporaryDirectory() as work:
            print(
                key,
                probe(args.cli.resolve(), design, Path(work), not args.bends),
                sep="\t",
                flush=True,
            )
