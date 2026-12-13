"""Generate warped polynomial shells with no CAD feature history."""

from boundary_atlas import Part, convert, BINARY
import FreeCAD
from pathlib import Path
import tempfile
import json
import subprocess
from random import Random
from math import isclose

V = FreeCAD.Vector


def shell(x, y, z, bump):
    faces = []
    for axis in range(3):
        for side in [0, 2]:

            def pole(i, j):
                p = [0] * 3
                p[axis] = side
                p[(axis + 1) % 3] = i
                p[(axis + 2) % 3] = j
                u, v, w = p
                return V(
                    x * u / 2,
                    y * v / 2,
                    z * w / 2
                    + (bump / 2 if u == 1 else 0)
                    - (bump / 4 if v == 1 else 0)
                    + (bump if p == [1, 1, 2] else 0),
                )

            surface = Part.BSplineSurface()
            surface.buildFromPolesMultsKnots(
                [[pole(i, j) for j in range(3)] for i in range(3)],
                [3, 3],
                [3, 3],
                [0, 1],
                [0, 1],
                False,
                False,
                2,
                2,
            )
            f = surface.toShape()
            if not side:
                f.reverse()
            faces.append(f)
    return Part.makeSolid(Part.makeShell(faces))


def exercise(root):
    rng = Random(0x5E74)
    for i in range(50):
        factor = rng.choice([0.5, 1, 2])
        x, y, z = [factor * rng.randint(10, 30) for _ in range(3)]
        bump = factor * rng.choice([-2, -1, 1, 2])
        shape = shell(x, y, z, bump)
        shape.rotate(V(), V(1, 1, 1), 120 * (i % 3))
        shape.translate(V(*[rng.randint(-30, 30) for _ in range(3)]))
        path = root / f"{i}.step"
        shape.exportStep(str(path))
        dest = root / str(i)
        convert(path, dest)
        path.unlink()
        data = json.loads((dest / "body.json").read_text())
        assert len(data["parents"]) == 1 and "edits" not in data
        job = json.loads(
            Path(
                "tests/regressions/pocket_source_domain/mechanical_job.json"
            ).read_text()
        )
        for group, index in [("supports", 4), ("loads", 5)]:
            job[group][0]["select"] = {"feature": f"face-{index}"}
        (dest / "job.json").write_text(json.dumps(job))
        subprocess.run(
            [BINARY, dest / "body.json", dest / "solution.json", dest / "job.json"],
            check=True,
        )
        solution = json.loads((dest / "solution.json").read_text())
        assert isclose(
            solution["integrated_volume_mm3"], x * y * (z + bump / 9), rel_tol=1e-10
        )
        assert solution["relative_residual"] < 1e-8


def refusals(root):
    for i, shape in enumerate(
        [
            Part.makeCylinder(2, 5),
            Part.makeBox(8, 9, 10).cut(Part.makeCylinder(1, 12, V(3, 3, -1))),
            shell(10, 12, 16, 12),
        ]
    ):
        path = root / f"invalid-{i}.step"
        shape.exportStep(str(path))
        dest = root / "refused"
        try:
            convert(path, dest)
        except ValueError:
            assert not dest.exists()
        else:
            raise AssertionError("unsupported shell accepted")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        refusals(Path(tmp))
        exercise(Path(tmp))
    print("50 history-free shell solves passed")
