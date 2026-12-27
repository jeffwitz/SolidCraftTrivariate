"""Exercise the installed command pair and a persistent SolidCraft edit."""

import json
import math
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path


def build(path, commands, *extra):
    subprocess.run(
        ["solidcraft-cli", "run", "-", *extra, "--save", path, "--quiet"],
        input=json.dumps(commands),
        text=True,
        check=True,
    )


def check(program, design, path, selection, area):
    p = subprocess.run(
        [program, "--study", design, path, "feature-1", selection, "1", "4"],
        text=True,
        stderr=subprocess.PIPE,
    )
    print(p.stderr, flush=True)
    p.check_returncode()
    (force,) = [
        float(line.split()[1])
        for line in p.stderr.splitlines()
        if line.startswith("force_N ")
    ]
    assert math.isclose(force, -area, rel_tol=1e-8)
    assert (path / "complete.txt").is_file()
    root = ET.parse(path / "result.vtu")
    data = root.find(".//PointData/DataArray")
    values = list(map(float, data.text.split()))
    peak = max(math.hypot(*v) for v in zip(*[iter(values)] * 3))
    assert 0 < peak < math.inf
    saved = path / "result.fieldcraft"
    # Reopen the embedded results without the interchange file.
    (path / "result.vtu").rename(path / "review.vtu")
    script = path / "reopen.json"
    script.write_text(
        json.dumps(
            [
                {"command": "file.open", "params": {"path": str(saved)}},
                {"command": "results.external.view", "params": {}},
            ]
        )
    )
    view = json.loads(
        subprocess.check_output(["fieldcraft-cli", "run", script, "--results"])
    )[-1]
    assert view["unit"] == "mm" and view["points"] * 3 == len(values)
    assert view["view"]["field"] == "u" and view["view"]["show"]
    assert view["view"]["component"] == "magnitude"
    print(design.name, "N", force, "peak_sample_mm", peak, flush=True)
    return peak


def run(program, cases, out):
    out.mkdir()
    for name, key, edits, areas in [
        (
            "counterbored_plate",
            "feature-3",
            [(3, {"radius": "6.0"})],
            [math.pi * (r * r - 2.75**2) for r in (5, 6)],
        ),
        (
            "flange_6_holes",
            "feature-2",
            [(2, {"radius": "20.0"})],
            [math.pi * (r * r - 10**2) for r in (18, 20)],
        ),
        (
            "rounded_pocket_blind",
            ",".join(f"feature-{i}" for i in range(2, 8)),
            [
                (2, {"length": "42.0"}),
                (3, {"length": "34.0"}),
                (6, {"base": [58, 15, 4]}),
                (7, {"base": [58, 35, 4]}),
            ],
            [a * 28 - (4 - math.pi) * 16 for a in (40, 42)],
        ),
    ]:
        src = json.loads((cases / (name + ".export.json")).read_text())["script"]
        design = out / (name + ".sc")
        build(design, src)
        first = check(program, design, out / name, key, areas[0])
        changed = out / (name + "-edit.sc")
        build(
            changed,
            [
                {"command": "timeline.edit", "params": {"feature": i, "set": s}}
                for i, s in edits
            ],
            "--in",
            design,
        )
        second = check(program, changed, out / (name + "-edit"), key, areas[1])
        assert first != second
        assert (out / name / "native.step").read_bytes() != (
            out / (name + "-edit") / "native.step"
        ).read_bytes()


if __name__ == "__main__":
    run(sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]).resolve())
