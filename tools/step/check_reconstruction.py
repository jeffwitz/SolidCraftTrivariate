"""Optional STEP round trips. Uses the FreeCAD Python environment."""

from reconstruct_prism import FreeCAD, Part, reconstruct
from math import isclose, pi
from pathlib import Path
from random import Random
import json
import tempfile

V = FreeCAD.Vector
BUILDER = Path("target/iter/examples/step_section")


def run(shape, out, volume, centroid=None):
    source = out / "input.step"
    shape.exportStep(str(source))
    dest = out / "native"
    data = reconstruct(source, dest, BUILDER)
    assert isclose(data["native_volume_mm3"], volume, rel_tol=1e-7)
    back = Part.read(str(dest / "world.step"))
    assert (
        back.isValid()
        and (
            V(*data["native_world_centroid_mm"])
            - (shape.Solids[0].CenterOfMass if centroid is None else centroid)
        ).Length
        < 1e-5
    )
    body = json.loads((dest / "feature.json").read_text())["body"]
    mapped = sorted(
        k for values in data["face_to_boundary_regions"].values() for k in values
    )
    assert mapped == list(range(len(body["boundary_regions"])))
    assert len(data["face_to_boundary_regions"]) == len(shape.Faces)
    try:
        reconstruct(source, dest, BUILDER)
    except ValueError:
        pass
    else:
        raise AssertionError("existing output replaced")


def generated(root):
    rng = Random(0x5E72)
    for i in range(50):
        factor = rng.choice([0.5, 1, 2, 4])
        x, y, h = [factor * rng.randint(12, 30) for _ in range(3)]
        r = factor * rng.randint(1, 3)
        shape = Part.makeBox(x, y, h).cut(
            Part.makeCylinder(r, h + 2, V(x / 2, y / 2, -1))
        )
        shape.rotate(V(), V(1, 1, 1), 120 * (i % 3))
        shape.translate(V(*[rng.randint(-30, 30) for _ in range(3)]))
        out = root / str(i)
        out.mkdir()
        run(shape, out, h * (x * y - pi * r * r))


def pockets(root):
    rng = Random(0x5E73)
    for i in range(50):
        factor = rng.choice([0.5, 1, 2])
        x, y, h = [factor * rng.randint(12, 30) for _ in range(3)]
        r = factor * rng.randint(1, 3)
        d = factor * rng.randint(2, 9)
        shape = Part.makeBox(x, y, h).cut(
            Part.makeCylinder(r, d + 1, V(x / 2, y / 2, h - d))
        )
        shape.rotate(V(), V(1, 1, 1), 120 * (i % 3))
        shape.translate(V(*[rng.randint(-30, 30) for _ in range(3)]))
        out = root / f"blind-{i}"
        out.mkdir()
        run(
            shape.toNurbs() if i % 2 else shape,
            out,
            h * x * y - d * pi * r * r,
            shape.Solids[0].CenterOfMass,
        )


def fixtures(root):
    box = Part.makeBox(30, 18, 6)
    parts = [
        box,
        box.cut(Part.makeBox(8, 5, 8, V(4, 4, -1))),
        box.cut(Part.makeCylinder(2, 8, V(8, 7, -1))).cut(
            Part.makeCylinder(2, 8, V(22, 9, -1))
        ),
        box.cut(Part.makeBox(10, 8, 8, V(21, 11, -1))),
    ]
    for i, base in enumerate(parts):
        for j in range(2):
            out = root / f"fixture-{i}-{j}"
            out.mkdir()
            s = base.copy()
            if j:
                s.scale(2)
                s.rotate(V(), V(1, 1, 1), 120)
                s.translate(V(-10, 6, 9))
            run(s, out, s.Volume)
    for i, shape in enumerate(
        [
            box.cut(Part.makeCone(2, 3, 5, V(6, 7, 3))).toNurbs(),
            box.cut(Part.makeSphere(1, V(6, 7, 3))),
            Part.makeCone(2, 3, 7),
        ]
    ):
        source = root / f"invalid-{i}.step"
        shape.exportStep(str(source))
        dest = root / "refused"
        try:
            reconstruct(source, dest, BUILDER)
        except ValueError:
            assert not dest.exists()
        else:
            raise AssertionError("unsupported source accepted")


def mechanics(root):
    """The STEP is removed before the second operation and both solves."""
    import subprocess

    shape = Part.makeBox(24, 18, 6).cut(Part.makeCylinder(3, 8, V(12, 9, -1)))
    source = root / "plate.step"
    shape.exportStep(str(source))
    plate = root / "plate"
    edited = root / "edited"
    reconstruct(source, plate, BUILDER)
    source.unlink()
    feature = plate / "feature.json"
    before = feature.read_bytes()
    subprocess.run(
        [BUILDER, "--chamfer", feature, edited, "import-hole1", "250000"], check=True
    )
    assert feature.read_bytes() == before
    job = json.loads(
        Path("tests/regressions/pocket_source_domain/mechanical_job.json").read_text()
    )
    job["material"] = dict(young_mpa=1000, poisson=0)
    job["loads"][0]["select"]["plane"]["coordinate_mm"] = 6
    job["loads"][0]["vector_mpa"] = [0, 0, 1]
    path = root / "job.json"
    path.write_text(json.dumps(job))
    for directory, rise in [(plate, 0), (edited, 0.25)]:
        out = directory / "solution.json"
        subprocess.run(
            [
                BUILDER.with_name("solve_polynomial_native"),
                directory / "feature.json",
                path,
                out,
                "--certified",
                "auto",
            ],
            check=True,
        )
        result = json.loads(out.read_text())
        volume = 6 * (432 - pi * 9) - pi * (3 * rise**2 + rise**3 / 3)
        assert isclose(result["integrated_volume_mm3"], volume, rel_tol=1e-8)
        assert result["relative_residual"] < 1e-8
        assert isclose(
            -result["reaction_force_n"][2], 432 - pi * (3 + rise) ** 2, rel_tol=1e-8
        )
        if not rise:
            assert isclose(result["strain_energy_n_mm"], volume / 2000, rel_tol=1e-8)


def pocket_mechanics(root):
    import subprocess

    source = root / "pocket.step"
    part = Part.makeBox(20, 16, 8).cut(Part.makeCylinder(2, 6, V(10, 8, 4)))
    part.toNurbs().exportStep(str(source))
    plate = root / "pocket"
    edited = root / "shallower"
    report = reconstruct(source, plate, BUILDER)
    assert report["parents"] == 5
    source.unlink()
    feature = plate / "feature.json"
    before = feature.read_bytes()
    subprocess.run(
        [BUILDER, "--depth", feature, edited, "import-pocket", "3000000"], check=True
    )
    assert feature.read_bytes() == before
    job = json.loads(
        Path("tests/regressions/pocket_source_domain/mechanical_job.json").read_text()
    )
    job["loads"][0]["select"]["plane"]["coordinate_mm"] = 8
    path = root / "pocket-job.json"
    path.write_text(json.dumps(job))
    for directory, depth in [(plate, 4), (edited, 3)]:
        out = directory / "solution.json"
        subprocess.run(
            [
                BUILDER.with_name("solve_polynomial_native"),
                directory / "feature.json",
                path,
                out,
                "--certified",
                "auto",
            ],
            check=True,
        )
        result = json.loads(out.read_text())
        assert result["parents"] == 5 and result["relative_residual"] < 1e-8
        assert isclose(
            result["integrated_volume_mm3"], 2560 - 4 * pi * depth, rel_tol=1e-8
        )
        for reaction, traction in zip(
            result["reaction_force_n"], job["loads"][0]["vector_mpa"], strict=True
        ):
            assert isclose(-reaction, traction * (320 - 4 * pi), rel_tol=1e-8)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        pockets(Path(tmp))
        fixtures(Path(tmp))
        generated(Path(tmp))
        mechanics(Path(tmp))
        pocket_mechanics(Path(tmp))
    print(
        "Reconstruction passed: 8 fixture runs, 50 seeded plates, 50 blind pockets, 3 refusals, two edits and four solves"
    )
