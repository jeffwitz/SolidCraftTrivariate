"""Integration checks with the FreeCAD Python environment and wide_columns."""

import sys

sys.path.insert(0, sys.prefix + "/lib")
import FreeCAD
import Part
import copy
import json
import math
import random
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).parent


def history(name):
    return json.loads((ROOT / "cases" / (name + ".export.json")).read_text())


def moved(model):
    # Similarity in the admitted vertical frame, including a quarter turn.
    result = copy.deepcopy(model)

    def xy(x, y):
        return [32 - 2 * y, 2 * x - 44]

    for command in result["script"]["commands"]:
        f = command["params"]["feature"]
        if f["type"] == "sketch":
            for p in f["sketch"]["points"][1:]:
                p["pos"] = xy(*p["pos"])
        elif f["type"] == "extrude":
            e = f["extent"]
            e["distance"] = str(2 * float(e["distance"]))
        elif f["type"] == "box":
            x, y, z = f["corner"]
            f["corner"] = [*xy(x, y + float(f["width"])), 2 * z]
            f["length"], f["width"] = f["width"], f["length"]
        else:
            assert f["type"] == "cylinder"
            x, y, z = f["base"]
            f["base"] = [*xy(x, y), 2 * z]
            a, b, c = f["axis"]
            f["axis"] = [-b, a, c]
        for k in ("length", "width", "height", "radius"):
            if k in f:
                f[k] = str(2 * float(f[k]))
    return result


def check(solver, model, expected, host=False):
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory)
        src = path / "in.json"
        src.write_text(json.dumps(model))
        run = subprocess.run(
            [solver, src, path / "native", "--placed"], capture_output=True
        )
        if expected is None:
            assert run.returncode == 1 and not list(path.glob("native*")), run
            return
        if run.returncode == 1 and b"Cost {" in run.stderr:
            assert not list(path.glob("native*"))
            return False
        assert run.returncode == 0, run.stderr
        body = Part.read(str(path / "native.step"))
        assert body.isValid() and len(body.Solids) == 1
        assert math.isclose(body.Volume, expected, rel_tol=1e-8), (
            body.Volume,
            expected,
        )
        if host:
            step = str(path / "host.step")
            subprocess.run(
                ["solidcraft-cli", "run", "-", "--out", step, "--quiet"],
                input=json.dumps(model["script"]),
                text=True,
                check=True,
            )
            other = Part.read(step)
            assert other.isValid() and len(other.Solids) == 1
            for a, b in [(body, other), (other, body)]:
                assert abs(a.cut(b).Volume) < 1e-7

    return True


def main(solver):
    for name, row in json.loads((ROOT / "expected.json").read_text()).items():
        print(name, flush=True)
        model = history(name)
        v = None if row["class"] == "horizontal" else row["volume_mm3"]
        assert check(solver, model, v, True) is not False
        assert check(solver, moved(model), 8 * v if v else None) is not False
    model = history("rounded_plate_arcs")
    pts = model["script"]["commands"][0]["params"]["feature"]["sketch"]["points"]
    pts[3]["pos"][1] += 1
    check(solver, model, None)
    rng = random.Random(47853)
    built = 0
    for i in range(64):
        model = history("rounded_plate_arcs")
        pts = model["script"]["commands"][0]["params"]["feature"]["sketch"]["points"]
        a, b, r = rng.randrange(60, 125), rng.randrange(45, 76), rng.randrange(2, 12)
        for p in pts[1:]:
            x, y = p["pos"]
            p["pos"] = [
                {0: 0, 6: r, 74: a - r, 80: a}[x],
                {0: 0, 6: r, 44: b - r, 50: b}[y],
            ]
        volume = 10 * (a * b - (4 - math.pi) * r * r)
        status = check(solver, model, volume)
        assert status == check(solver, moved(model), 8 * volume)
        if not status:
            print("D8 refusal", i, a, b, r, flush=True)
        built += int(status)
    print("admitted", built, "of 64")
    assert built >= 50
    print("All checks passed")


if __name__ == "__main__":
    main(sys.argv[1])
