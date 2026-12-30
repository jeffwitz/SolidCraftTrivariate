#!/usr/bin/env python3
"""Replay all public sections. Keep the primary and offline decisions separate."""

from argparse import ArgumentParser
import json
from pathlib import Path
import subprocess
import sys

from replay import CASES, read
from tangent import verify


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("bin", type=Path)
    parser.add_argument("material", type=Path)
    parser.add_argument("--invariance", action="store_true")
    args = parser.parse_args()
    args.bin = args.bin.resolve()
    args.material = args.material.resolve()
    here = Path(__file__).parent
    flags = ["--invariance"] if args.invariance else []
    command = [
        sys.executable,
        "-B",
        here / "replay.py",
        args.out,
        args.bin,
        args.material,
        "--aliases",
        *flags,
    ]
    primary = subprocess.run(command)
    rows = read(args.out / "results.json")
    poses = [0, 17, 90] if args.invariance else [0, 17]
    expected = {f"{case.stem}_{a}" for case in CASES for a in poses}
    if set(rows) != expected:
        raise ValueError("incomplete primary replay")
    outcomes = {}
    failures = []
    for name, row in rows.items():
        path = args.out / name
        status = row["status"]
        if status == "refused":
            try:
                result = verify(path, path / "review", args.bin, args.material)
                mode = (
                    "bounded transition" if result["max_movement_mm"] else "transition"
                )
            except Exception as e:
                outcomes[name] = dict(primary=row, exception=repr(e), status="failed")
                failures.append(name)
                continue
        elif status in ("exact", "bounded"):
            mode = status
            result = row
        else:
            failures.append(name)
            outcomes[name] = row
            continue
        a = result["whole_faces"]
        if a["cells"] * 6 != 2 * a["paired_faces"] + a["exterior_faces"]:
            raise ValueError("unaccounted face")
        outcomes[name] = dict(
            status=mode,
            primary=status,
            solidcraft_mm3=row["original_mm3"],
            native_mm3=result["volume_mm3"],
            relative=result["relative"],
            whole_faces=a,
        )
        print(name, mode, result["relative"], a["cells"], flush=True)
    (args.out / "review.json").write_text(
        json.dumps(outcomes, indent=2, allow_nan=False) + "\n"
    )
    if failures or primary.returncode:
        raise SystemExit(
            f"primary exit {primary.returncode}, unresolved reviews {failures}"
        )
    print(len(outcomes), "geometries checked, no solver admission inferred")


if __name__ == "__main__":
    main()
