"""Reproduce the two offline column-field regression grids."""
import argparse
import math
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
REF = HERE / "references"
INPUTS = HERE.parents[1] / "tests" / "regressions"


def make_bodies(args, out, names):
    for name in sorted(names):
        prefix, source = name.split("_", 1)
        folder = {"gestures": "material_cells", "placement": "placed_cells"}[prefix]
        fixture = REF / (name + ".body.json")
        if args.use_wide_fixture and fixture.is_file():
            print("Reading the checked-width fixture", fixture.name, flush=True)
            (out / fixture.name).write_bytes(fixture.read_bytes())
            continue
        subprocess.run(
            [args.builder, INPUTS / folder / (source + ".export.json"), out / name, "--placed"],
            check=True, stdout=subprocess.DEVNULL,
        )


def check(args, folder, spacing, rows):
    names = [name for step, name in rows if step == spacing]
    if len(names) != 11:
        raise ValueError("incomplete reference")
    paths = [folder / (name + ".body.json") for name in names]
    raw = subprocess.check_output([args.solver, spacing, *paths], text=True)
    for name, line in zip(names, raw.splitlines(), strict=True):
        file, n, work, volume, residual, shared, gauges, jump, affine = line.rsplit(maxsplit=8)
        count, expected, size, walls, different = rows[spacing, name]
        errors = [abs(float(work) / float(expected) - 1), abs(float(volume) / float(size) - 1),
                  float(residual), float(jump), float(affine)]
        if (Path(file).name != name + ".body.json" or
                (n, shared, gauges) != (count, walls, different) or
                any(not math.isfinite(x) or abs(x) > 1e-8 for x in errors)):
            raise ValueError(f"{spacing} {name} mismatch {line} {errors}")
        print(spacing, name, n, *errors, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--bodies", type=Path)
    source.add_argument("--builder", type=Path)
    parser.add_argument("--use-wide-fixture", action="store_true")
    args = parser.parse_args()
    if args.use_wide_fixture and not args.builder:
        parser.error("--use-wide-fixture requires --builder")
    rows = {}
    for line in (REF / "prototype.txt").read_text().splitlines():
        h, name, *data = line.split()
        rows[h, name] = data
    with tempfile.TemporaryDirectory() as temp:
        folder = args.bodies or Path(temp)
        if args.builder:
            make_bodies(args, folder, {name for _, name in rows})
        for h in ("4", "6"):
            check(args, folder, h, rows)


if __name__ == "__main__":
    main()
