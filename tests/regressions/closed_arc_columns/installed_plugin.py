"""Add public installed-study cases to the standard suite in an isolated folder."""

from pathlib import Path
import json
import shutil
import subprocess
import sys


def main(wasm, designs, root):
    source = Path(__file__).resolve().parents[3] / "plugins/solidcraft-trivariate"
    stage = root / "solidcraft-trivariate"
    shutil.copytree(source / "icons", stage / "icons")
    tests = stage / "tests"
    shutil.copytree(source / "tests", tests)
    shutil.copyfile(source / "plugin.json", stage / "plugin.json")
    shutil.copyfile(wasm, stage / "solidcraft-trivariate.wasm")
    case = json.loads((source / "tests/snapshot-timeline.json").read_text())
    case["params"] = {"build_placed": True}
    case["expect"]["files"] = [
        "companion/placed." + k for k in ("body.json", "step", "timeline.json")
    ]
    names = []
    for path in sorted(designs.glob("*.sc")):
        case["design"] = path.name
        names.append(path.stem)
        shutil.copyfile(path, tests / path.name)
        (tests / (path.stem + ".json")).write_text(json.dumps(case))
    assert names
    subprocess.run(
        [
            "solidcraft-cli",
            "plugin",
            "test",
            stage,
            "--require-cases",
            "--out",
            root / "results",
        ],
        check=True,
    )


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
