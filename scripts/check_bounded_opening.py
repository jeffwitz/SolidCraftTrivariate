import sys
import json
from pathlib import Path
import math
import subprocess
from fractions import Fraction


def run(exe, out):
    import FreeCAD as fc
    import Part
    from check_transverse_contours import history, commands
    from check_layered_columns import moved

    out.mkdir(parents=True)
    job = commands((40, 40, 5, 20, 5, 20, 39, 23, 4))
    job[0]["params"]["height"] = 12
    job[2]["params"]["height"] = 12
    host = out / "host.step"
    spec = out / "host.json"
    spec.write_text(json.dumps([job[0], job[2]]))
    subprocess.run(
        [
            "solidcraft-cli",
            "run",
            spec,
            "--validation",
            "each_step",
            "--param-check",
            "strict",
            "--out",
            host,
            "--quiet",
        ],
        check=True,
        capture_output=True,
    )
    model = history(commands((40, 40, 5, 20, 5, 20, 39, 23, 4)))
    model["operations"] = model["operations"][1:]
    model["operations"][0]["z_interval_mm"] = [0, 12]
    model["height_mm"] = 12
    ideal = Part.Shape()
    ideal.read(str(host))
    for k, j in enumerate([model, moved(model)]):
        path = out / f"in{k}.json"
        path.write_text(json.dumps(j))
        result = subprocess.run(
            [exe, path, out / f"out{k}", "--bounded"], text=True, capture_output=True
        )
        if result.returncode:
            raise RuntimeError(result.stderr)
        lines = result.stdout.splitlines()
        info = lines[1].split()
        if info[:2] != ["bounded", "translation"]:
            raise ValueError("missing certificate")
        shift = [float(Fraction(t)) for t in info[3:5]]
        bound = math.sqrt(float(Fraction(info[-1])))
        if k:
            dx, dy = shift[1] / 2, -shift[0] / 2
        else:
            dx, dy = shift
        native = Part.Shape()
        native.read(str(out / f"out{k}.step"))
        if k:
            native = native.transformGeometry(
                fc.Matrix(0, 0.5, 0, 6.5, -0.5, 0, 0, 8.5, 0, 0, 0.5, 0, 0, 0, 0, 1)
            )
        adjusted = Part.makeBox(40, 40, 12).cut(
            Part.makeCylinder(4, 12, fc.Vector(39 + dx, 23 + dy, 0))
        )
        if not all(
            s.isValid() and len(s.Solids) == 1 for s in [native, ideal, adjusted]
        ):
            raise ValueError("invalid solid")
        quadrature = float(lines[0]) / (8 if k else 1)
        if (
            bound > 0.001
            or adjusted.cut(native).Volume
            or native.cut(adjusted).Volume
            or abs(quadrature / adjusted.Volume - 1) > 1e-6
            or abs(native.Volume / adjusted.Volume - 1) > 1e-6
        ):
            raise ValueError("adjusted reconstruction mismatch")
        print(
            dict(
                input=k,
                bound_um=1000 * bound,
                shift_mm=[dx, dy],
                host=ideal.Volume,
                native=native.Volume,
                quadrature=quadrature,
                missing=ideal.cut(native).Volume,
                extra=native.cut(ideal).Volume,
            )
        )


if __name__ == "__main__":
    sys.path.insert(0, sys.prefix + "/lib")
    from check_bounded_opening import run as invoke

    invoke(sys.argv[1], Path(sys.argv[2]))
