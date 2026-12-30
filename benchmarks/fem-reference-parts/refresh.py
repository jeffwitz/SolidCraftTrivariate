"""Rebuild one analysis companion from an edited SolidCraft document."""

import argparse
from pathlib import Path
import shutil
import tempfile

from designs import cli, timeline, place, compare, pack_companions
from ledger import sha
from records import dump


def refresh(drawing, dest, tools, allow_contacts):
    if dest.exists() or drawing.suffix != ".sc":
        raise ValueError("use a .sc drawing and a new output directory")
    dest.parent.mkdir(parents=True, exist_ok=True)
    before = sha(drawing)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        work = Path(tmp)
        export = work / "inspect.json"
        dump(
            export, {"commands": [{"command": "timeline.export_script", "params": {}}]}
        )
        history = timeline(drawing, export)
        summary = cli("--in", drawing)
        if summary["body_count"] != 1 or not summary["bodies"][0]["closed"]:
            raise ValueError("expected exactly one closed volume")
        dump(work / "source.json", history)
        dump(work / "source.summary.json", summary["bodies"][0])
        cli("--in", drawing, "--out", work / "source.step")
        audit = place(
            tools / "replay_native_history",
            work,
            "source",
            tools / "wide_columns" if allow_contacts else None,
        )
        cuts = compare(tools / "material", work, "source")
        output = work / "bundle"
        output.mkdir()
        packed = pack_companions(work / "source", output)
        if sha(drawing) != before:
            raise ValueError("drawing changed during export")
        dump(
            output / "verification.json",
            dict(source=before, placement=audit, comparison=cuts, compressed=packed),
        )
        shutil.copyfile(work / "source.step", output / "design.step")
        output.rename(dest)
        print(dest, audit["parents"], "parents", audit["construction"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("drawing", type=Path)
    parser.add_argument("new_folder", type=Path)
    parser.add_argument("--tools", type=Path, required=True)
    parser.add_argument(
        "--allow-bounded",
        action="store_true",
        help="explicitly allow a checked, bounded copy when the exact contact gate refuses",
    )
    args = parser.parse_args()
    refresh(
        args.drawing.resolve(),
        args.new_folder.resolve(),
        args.tools.resolve(),
        args.allow_bounded,
    )
