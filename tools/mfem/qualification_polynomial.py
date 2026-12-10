"""Exercise a polynomial Q2 field on unchanged degree-4, multispan NURBS maps.

The generated regular cubes have an analytic uniaxial displacement. At least
one direction is elevated and contains an internal knot. Adjacent patches
retain their original interface orientation and homogeneous gauge.
"""

import argparse
import json
import subprocess
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np
from common_job import prepare
from native_geometry import build_mesh
from qualification import affine_case


def mixed_case(index):
    case, body, mapping = affine_case(index, include_native=True)
    for p, entry in zip(body["parents"], mapping["parents"]):
        # The paired faces have normal u on both parents. A change to the u
        # partition therefore leaves both tangential traces unchanged.
        degree = 3 + index % 2
        knots = (
            [Fraction(0)] * (degree + 1)
            + [Fraction(1, 3)]
            + [Fraction(1)] * (degree + 1)
        )
        orig = p["controls"]
        coords = [
            sum(knots[i + 1 : i + degree + 1]) / degree for i in range(degree + 2)
        ]

        def control(t, j, k):
            a, b = orig[3 * j + k], orig[18 + 3 * j + k]
            # One integer gauge for the whole patch preserves the entire map.
            return [int(3 * degree * ((1 - t) * x + t * y)) for x, y in zip(a, b)]

        p["controls"] = [
            control(t, j, k) for t, j, k in product(coords, range(3), range(3))
        ]
        p["degrees"][0] = degree
        p["knots"][0] = [[k.numerator, k.denominator] for k in knots]
        p["shape"][0] = degree + 2
        entry.update({key: p[key] for key in ("degrees", "knots", "shape")})
    return case, body, mapping


def check(solver, out):
    out.mkdir(parents=True, exist_ok=True)
    worst = dict(energy=0, volume=0, resultant=0, residual=0)
    for i in range(50):
        (_, job, resolved, _, energy, volume, load), body, mapping = mixed_case(i)
        mesh, attrs = build_mesh(body, mapping, resolved)
        geometry = out / "trial.mesh"
        params = out / "trial.params"
        result = out / "trial.json"
        geometry.write_text(mesh)
        params.write_text(prepare(job, resolved, attrs))
        subprocess.run(
            [solver, geometry, params, result, "--polynomial-q2"], check=True
        )
        data = json.loads(result.read_text())
        if len(data["sampled_cells"]) != 2 * len(body["parents"]):
            raise ValueError(f"{i}: missing knot span")
        errors = dict(
            energy=abs(data["strain_energy_n_mm"] / energy - 1),
            volume=abs(data["volume_mm3"] / volume - 1),
            resultant=np.linalg.norm(data["applied_force_n"] - load)
            / np.linalg.norm(load),
            residual=data["relative_residual"],
        )
        for name, value in errors.items():
            if not value <= 1e-8:
                raise ValueError(f"{i}: {name} error {value}")
            worst[name] = max(worst[name], value)
    print(json.dumps(dict(passed=50, maximum=worst), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    check(args.solver.resolve(), args.output)
