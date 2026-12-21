#!/usr/bin/env python3
"""Apply a prepared migration or exercise a single design edit on a copy.

Usage: shared_crossing.py WORKSPACE INPUT.sc OUTPUT.sc [--depth-mm | --height-mm | --radius-mm | --bevel-mm LENGTH]
Run the crossing reader's migrate command first for an old revision. Never
run concurrently with the desktop on the same workspace.
"""

import argparse
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("workspace", type=Path)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    edit_group = p.add_mutually_exclusive_group()
    for flag in ("depth", "height", "radius", "bevel"):
        edit_group.add_argument(f"--{flag}-mm", type=float)
    args = p.parse_args()
    root = args.workspace.resolve(strict=True)
    src = args.source.resolve(strict=True)
    dst = args.output.absolute()
    if (
        not __debug__
        or dst.exists()
        or dst.is_symlink()
        or dst.parent.resolve() != root
    ):
        p.error("use assertions and a new filename in the workspace")
    if src.parent != root or src.suffix != ".sc" or dst.suffix != ".sc":
        p.error("use .sc copies in the workspace")
    scripts = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(scripts))
    import runop
    from design_tree import call, edit, inspect_plugin, read
    from canonical_crossing import consume

    before = src.read_bytes()
    inspect_plugin()
    companion = root / "companion"
    row = None
    choices = {
        "tree-cut": dict(depth_mm=args.depth_mm),
        "tree-height": dict(height_mm=args.height_mm),
        "tree-fillet": dict(radius_mm=args.radius_mm),
        "tree-chamfer": dict(distance_mm=args.bevel_mm, second_mm=args.bevel_mm),
    }
    selected = [(k, v) for k, v in choices.items() if None not in v.values()]
    if not selected:
        op = runop.plugin("design-tree", {"adopt": True})
    else:
        old = read(src)
        ((entry, dims),) = selected
        (row,) = [r for r in old if r["entry"] == entry]
        if all(row["params"][k] == v for k, v in dims.items()):
            p.error("supply a changed value for the stale-handle check")
        op = edit(row, **dims)
        pending = call(src, "prepare", [op])
        if pending.get("state") == "queued":
            assert consume(companion, Path(os.environ["SCT_CROSSING_SIGNING_KEY"]))
    with TemporaryDirectory(dir=root) as work:
        saved = Path(work) / dst.name
        applied = call(src, "apply", [op], saved)
        assert applied["updated"] and read(saved) == applied["operations"]
        if row:
            assert [r["target"] for r in old] == [
                r["target"] for r in applied["operations"]
            ]
            for before_row, after_row in zip(old, applied["operations"], strict=True):
                values = {k: v for k, v in before_row["params"].items() if k != "row"}
                if before_row == row:
                    values.update(dims)
                assert values == {
                    k: v for k, v in after_row["params"].items() if k != "row"
                }
            call(saved, "stale", [op], expected_error="périmé")
        assert runop.measure(str(saved))[1] and src.read_bytes() == before
        subprocess.run(
            [
                sys.executable,
                scripts / "check_native_feature_document.py",
                saved,
                "--companion",
                companion,
                "--kernel",
                scripts / "canonical_crossing.py",
                "--json",
                dst.with_suffix(".audit.json"),
            ],
            check=True,
        )
        os.link(saved, dst)


if __name__ == "__main__":
    main()
