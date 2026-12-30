"""Add public installed-study cases to the standard suite in an isolated folder."""

from pathlib import Path
import json
import shutil
import subprocess
import sys


def main(wasm, designs, root, reference=None):
    source = Path(__file__).resolve().parents[3] / "plugins/solidcraft-trivariate"
    stage = root / "solidcraft-trivariate"
    shutil.copytree(source / "icons", stage / "icons")
    tests = stage / "tests"
    shutil.copytree(source / "tests", tests)
    shutil.copyfile(source / "plugin.json", stage / "plugin.json")
    shutil.copyfile(wasm, stage / "solidcraft-trivariate.wasm")
    case = json.loads((source / "tests/snapshot-timeline.json").read_text())
    case["params"] = {"build_placed": True}
    artifacts = ("body.json", "step", "timeline.json")
    names = []
    for path in sorted(designs.glob("*.sc")):
        # The desktop writes all three files compressed when any one
        # exceeds its per-file allowance. Determine the expected names
        # independently from the offline replay, before running the host.
        packed = False
        if reference is not None:
            prefix = reference / path.stem
            if prefix.exists():
                outputs = [prefix / "source" / ("placed." + k) for k in artifacts[:2]]
                outputs.append(prefix / "source.json")
                packed = max(out.stat().st_size for out in outputs) > (1 << 20)
        suffix = ".gz" if packed else ""
        case["expect"]["files"] = [
            "companion/placed." + k + suffix for k in artifacts
        ]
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
