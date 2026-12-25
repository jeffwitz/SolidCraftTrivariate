"""Development regressions only. Compare complete material in both directions."""

from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys
from check_layered_columns import moved

CASES = Path(__file__).resolve().parents[1] / "tests/regressions/external_overlay"


def box(x, y, z, length, width, height, operation="cut"):
    return dict(
        command="solid.box",
        params=dict(
            corner=[x, y, z],
            length=length,
            width=width,
            height=height,
            operation=operation,
        ),
    )


def bore(x, y, r, z=0):
    return dict(
        command="solid.cylinder",
        params=dict(base=[x, y, z], radius=r, height=12 - z, operation="cut"),
    )


def with_seat(model):
    """Add a larger-diameter pocket at the first pilot on a public disk."""
    from copy import deepcopy

    copy = deepcopy(model)
    seat = deepcopy(copy["operations"][0])
    seat.update(id="seat", operation_id="seat-op", z_interval_mm=[6, 12])
    first = seat["nurbs_entities"][0]["controls"][0]
    cx, cy = first[0] - 4, first[1]
    for i, edge in enumerate(seat["nurbs_entities"]):
        edge["id"] = f"seat-{i}"
        for p in edge["controls"]:
            x, y, w = p
            p[:] = [3 * x - cx * w, 3 * y - cy * w, 2 * w]
    copy["operations"].append(seat)
    return copy


def reference(case, out):
    # Authored from nominal dimensions independently of the NURBS controls.
    commands = [box(0, 0, 0, 80, 60, 12, "new")]
    if case.startswith("1_"):
        commands.append(bore(20, 30, 6))
    elif case.startswith("2_"):
        commands.append(bore(79, 30, 4))
    elif case.startswith("3_"):
        commands.extend([box(50, -2, 7, 32, 64, 5), bore(50, 30, 5)])
    elif case.startswith("4_"):
        commands.extend([box(15, 15, 5, 30, 30, 7), bore(45, 30, 5, 8)])
    elif case.startswith("5_"):
        if "notch" in case:
            commands.append(box(65, 20, 5, 17, 20, 7))
        if "counterbore" in case:
            commands.extend([bore(25, 30, 4), bore(25, 30, 7, 6)])
    elif case.startswith("6_"):
        radius, first, second = {
            "a": (30, (24, 40, 4), (38, 46, 5)),
            "b": (30, (30, 18, 4), (40, 24, 5)),
            "c": (35, (20, 30, 4), (38, 46, 5)),
            "d": (35, (30, 18, 4), (40, 24, 5)),
        }[case[-1]]
        stock = bore(radius, radius, radius)
        stock["params"]["operation"] = "new"
        commands = [stock, bore(*first), bore(*second)]
        if case.startswith("6_seat_"):
            commands.append(bore(*first[:2], 6, 6))
    else:
        raise ValueError(case)
    if case.endswith("_plus_bore"):
        commands.append(bore(15, 15, 5))
    path = out / (case + ".commands.json")
    step = out / (case + ".host.step")
    path.write_text(json.dumps(commands))
    subprocess.run(
        [
            "solidcraft-cli",
            "run",
            path,
            "--validation",
            "each_step",
            "--param-check",
            "strict",
            "--out",
            step,
            "--quiet",
        ],
        check=True,
        capture_output=True,
    )
    return step


def adjusted(case, lines, turn):
    import FreeCAD as fc
    import Part

    (line,) = [row for row in lines if row.startswith("bounded translation")]
    info = line.split()
    if info[2] != '"f2-op"' or int(info[6]) != 2:
        raise ValueError(line)
    x, y = map(Fraction, info[3:5])
    bound = Fraction(info[-1])
    if not x * x + y * y <= bound <= Fraction(1, 1000) ** 2:
        raise ValueError(line)
    dx, dy = (y / 2, -x / 2) if turn else (x, y)
    target = Part.makeBox(80, 60, 12).cut(
        Part.makeCylinder(4, 12, fc.Vector(79 + float(dx), 30 + float(dy), 0))
    )
    if case.endswith("_plus_bore"):
        target = target.cut(Part.makeCylinder(5, 12, fc.Vector(15, 15, 0)))
    return target


def run(exe, out):
    import FreeCAD as fc
    import Part

    out.mkdir(parents=True)
    previous = sorted(CASES.glob("*.json"))
    mixed = sorted((CASES.parent / "mixed_columns").glob("*.json"))
    paths = previous + mixed
    if len(previous) != 7 or len(mixed) != 7:
        raise ValueError("incomplete public corpus")
    cases = {path.stem: json.loads(path.read_text()) for path in paths}
    cases.update(
        {
            "6_seat_" + key[-1]: with_seat(model)
            for key, model in cases.items()
            if key.startswith("6_disc_")
        }
    )
    for case, model in cases.items():
        ideal = Part.Shape()
        ideal.read(str(reference(case, out)))
        bounded = case.startswith("2_")
        flags = (
            ["--bounded"]
            if bounded
            else ["--aligned-clocks"]
            if case.startswith("1_")
            else []
        )
        for turn, recipe in enumerate([model, moved(model)]):
            stem = out / f"{case}-{turn}"
            src = stem.with_suffix(".json")
            src.write_text(json.dumps(recipe))
            result = subprocess.run(
                [exe, src, stem, *flags], capture_output=True, text=True
            )
            if result.returncode:
                raise RuntimeError(f"{src}: {result.stderr}")
            if case.startswith("1_"):
                changes = stem.with_suffix(".clocks.txt").read_text().splitlines()
                if len(changes) != (0 if "alternating" in case else 2):
                    raise ValueError(f"{stem}: missing or unexpected clock change")
                replay = out / (stem.name + "-replay")
                subprocess.run(
                    [exe, stem.with_suffix(".normalized.json"), replay, "--aligned"],
                    check=True,
                    capture_output=True,
                )
                if (
                    replay.with_suffix(".body.json").read_bytes()
                    != stem.with_suffix(".body.json").read_bytes()
                ):
                    raise ValueError(f"{stem}: saved recipe did not reproduce the body")
            lines = result.stdout.splitlines()
            certificates = [
                line for line in lines if line.startswith("bounded translation")
            ]
            if len(certificates) != int(bounded):
                raise ValueError(f"{stem}: unexpected translation count")
            native = Part.Shape()
            native.read(str(stem.with_suffix(".step")))
            if turn:
                native = native.transformGeometry(
                    fc.Matrix(0, 0.5, 0, 6.5, -0.5, 0, 0, 8.5, 0, 0, 0.5, 0, 0, 0, 0, 1)
                )
            target = adjusted(case, lines, turn) if bounded else ideal
            if not all(
                s.isValid() and len(s.Solids) == 1 for s in [native, target, ideal]
            ):
                raise ValueError(f"{stem}: invalid or multiple solids")
            a, b = native.Solids[0], target.Solids[0]
            missing, extra = abs(b.cut(a).Volume), abs(a.cut(b).Volume)
            volume = float(lines[0]) / (8 if turn else 1)
            if (
                missing
                or extra
                or not all(abs(v / b.Volume - 1) < 1e-6 for v in [a.Volume, volume])
            ):
                raise ValueError(
                    f"{stem}: {volume} {a.Volume} {b.Volume} {missing} {extra}"
                )
            print(
                json.dumps(
                    dict(
                        case=case,
                        bound_um=1000
                        * float(Fraction(certificates[0].split()[-1])) ** 0.5
                        if bounded
                        else None,
                        transformed=bool(turn),
                        target="adjusted" if bounded else "host",
                        missing=missing,
                        extra=extra,
                        quadrature=volume,
                        host=ideal.Volume,
                        native=a.Volume,
                        host_volume_delta=volume - ideal.Volume,
                    )
                ),
                flush=True,
            )


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve(), Path(sys.argv[2]))
