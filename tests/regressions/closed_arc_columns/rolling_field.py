"""Invoke FieldCraft's stored step on the same histories as rolling_plugin.

Run with a fieldcraft-cli executable and a fresh output directory.
"""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile


def run(cli, path, commands):
    path.write_text(json.dumps(commands, indent=2))
    process = subprocess.run(
        [cli, "run", path.name, "--results"],
        cwd=path.parent, capture_output=True, text=True,
    )
    if process.returncode:
        raise RuntimeError(f"{path}\n{process.stderr}\n{process.stdout}")
    return json.loads(process.stdout)


def make_study(cli, source, recipe):
    study = source.with_suffix(".fc")
    script = json.loads(recipe.read_text())
    script[0]["params"]["path"] = source.name
    script[-1]["params"]["path"] = study.name
    run(cli, source.with_suffix(".setup.json"), script)
    with zipfile.ZipFile(study) as f:
        embedded, = [p for p in f.namelist() if p.startswith("geometry/") and p.endswith(".sc")]
        assert f.read(embedded) == source.read_bytes()
        model = json.loads(f.read("model.json"))
        method = model["steps"][0]["method"]
        assert method == {"type": "iga", "resolve": "native_uniform", "spacing": 0.03}
    return study


def check_study(cli, study):
    # Reopen in an unrelated directory with only the embedded design available.
    with tempfile.TemporaryDirectory() as work:
        path = Path(work)
        copy = path / study.name
        copy.write_bytes(study.read_bytes())
        replies = run(cli, path / "solve.json", [
            {"command": "file.open", "params": {"path": copy.name}},
            {"command": "solve.run", "params": {}},
            {"command": "results.path", "params": {
                "field": "von_mises", "points": [[80, 0, 0], [80, 0, 2]], "samples": 3,
            }},
        ])
    study.with_suffix(".results.json").write_text(json.dumps(replies, indent=2))
    step, = next(row["steps"] for row in replies if isinstance(row, dict) and "steps" in row)
    r = step["summary"]
    assert r["method"] == "iga" and r["resolve"] == "native_uniform"
    assert r["volume_solver"] == "parents" and r["volumes"] == 5
    assert r["unknowns"] > 0 and math.isfinite(r["strain_energy"]) and r["strain_energy"] > 0
    reaction, = r["reactions"]
    assert reaction["face"] == "F1:-x"
    assert math.dist(r["applied_total"], [-500, 0, 0]) < 1e-5
    assert math.dist(r["reaction_total"], [500, 0, 0]) < 1e-5
    values = replies[-1]["values"]
    assert len(values) == 3 and all(map(math.isfinite, values))
    print(study.stem, r["volume_solver"], r["volumes"], r["unknowns"],
          r["strain_energy"], r["applied_total"], r["reaction_total"], flush=True)


def replay(cli, work):
    from rolling_plugin import make_designs

    designs = make_designs(work)
    inputs = sorted(designs.glob("*.sc"))
    assert len(inputs) == 3
    for source in inputs:
        study = make_study(cli.resolve(), source, Path(__file__).with_name("rolling_step.json"))
        check_study(cli.resolve(), study)


if __name__ == "__main__":
    replay(*map(Path, sys.argv[1:]))
