"""Rebuild three native two-edge histories and run the installed plugin harness.

Run with a component path and a fresh output directory as arguments.
"""
import json
from pathlib import Path
import subprocess
import sys

from installed_plugin import main as installed


def make_designs(work):
    designs = work / "designs"
    designs.mkdir(parents=True)
    source = Path(__file__).resolve().parents[1] / "rectangular_floor.export.json"
    for first, last in [(1, "fillet"), (2, "fillet"), (2, "chamfer")]:
        name = f"incident-{first}-{last}"
        script = json.loads(source.read_text())["script"]
        for (kind, size, point) in [
            ("fillet", first, [20, 25, 4]),
            (last, 1, [40, 35, 4]),
        ]:
            dimension = "radius" if kind == "fillet" else "distance"
            script["commands"].append({
                "command": "solid." + kind,
                "params": {
                    "body": "Body1", "edges": [point],
                    "tangent_chain": True, dimension: f"{size} mm",
                },
            })
        path = designs / (name + ".json")
        path.write_text(json.dumps(script))
        subprocess.run(["solidcraft-cli", "run", path.name, "--save", name + ".sc",
                        "--out", name + ".step", "--quiet"], check=True, cwd=designs)
    return designs


def replay(component, work):
    installed(component, make_designs(work), work / "installed")


if __name__ == "__main__":
    replay(*map(Path, sys.argv[1:]))
