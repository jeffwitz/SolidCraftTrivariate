"""Selection, solution and readback for the certified straight-sweep profile."""

import hashlib
from importlib.util import find_spec
import json
from pathlib import Path
import numpy as np

from .recipe_elastic import solve
from . import rim_space
from .recipe_space import OutsideRecipe, Space, columns, response

BASIS = "recipe_rational_axial_c1"


def prepare(raw, problem, certifier):
    if (
        problem["formulation"] != "displacement"
        or problem["order"] < 8
        or problem["supports"]
        != [{"select": {"feature": "start"}, "components": [0, 1, 2]}]
        or len(problem["loads"]) != 1
        or problem["loads"][0]["select"] != {"feature": "end"}
    ):
        raise OutsideRecipe(
            "Sweep requires displacement, q >= 8, start clamp and end traction."
        )
    if any(type(x) is not int for x in problem["supports"][0]["components"]):
        raise ValueError("invalid support components")
    if find_spec("gmpy2") is None:
        raise OutsideRecipe("Exact section elevation needs gmpy2.")
    return field(columns(certifier, raw, problem["plan"]["max_cells"]), raw)


def field(rows, raw):
    return rim_space.Volume(rows, raw) if "span" in rows[0] else Space(rows)


def checksum(rows):
    return hashlib.sha256(json.dumps(rows, sort_keys=True).encode()).hexdigest()


def input_hashes(feature, job):
    return {
        key: hashlib.sha256(Path(p).read_bytes()).hexdigest()
        for key, p in (("feature", feature), ("job", job))
    }


def run(space, problem, inputs, out, feature, job):
    traction = np.array(problem["loads"][0]["vector_mpa"], float)
    u, result = solve(space, problem["material"], problem["order"], lambda xy: traction)
    result.update(
        field_basis=rim_space.BASIS if isinstance(space, rim_space.Volume) else BASIS,
        continuity="auto",
        analysis_subdivisions=1,
        analysis_h_level=0,
        independent_scalar_dofs=space.size,
        target_relative_residual=1.0e-8,
        inputs=inputs,
        recipe_sha256=checksum(space.rows),
        displacement_coefficients=u.tolist(),
    )
    # A migrated revision owns the only lattice. Archive the field and the
    # fingerprint of its exact extraction, not a second geometry in result.json.
    if "native_parent_id" in space.rows[0]:
        result["native_sweep_spans"] = len(space.rows)
    else:
        result["recipe_columns"] = space.rows
    encoded = json.dumps(result, allow_nan=False)
    if inputs != input_hashes(feature, job):
        raise ValueError("Geometry or job changed during the sweep solve.")
    (out / "result.json").write_text(encoded)


def view(result, feature, job):
    if result["inputs"] != input_hashes(feature, job):
        raise ValueError("Geometry or job changed after the sweep solve.")
    if "native_sweep_spans" in result:
        if "recipe_columns" in result:
            raise ValueError("unexpected second sweep geometry")
        certifier = (
            Path(__file__).resolve().parents[2]
            / "target/release/examples/physical-grid-cells"
        )
        n = result["native_sweep_spans"]
        rows = columns(certifier, Path(feature).read_bytes(), n)
        if len(rows) != n or not all("native_parent_id" in r for r in rows):
            raise ValueError("wrong native sweep revision")
    else:
        rows = result["recipe_columns"]
    if result["recipe_sha256"] != checksum(rows):
        raise ValueError("sweep chart archive changed")
    s = field(rows, Path(feature).read_bytes())
    full = isinstance(s, rim_space.Volume)
    if result["field_basis"] != (rim_space.BASIS if full else BASIS):
        raise ValueError("field basis mismatch")
    u = np.asarray(result["displacement_coefficients"])
    if u.shape != (s.size, 3) or s.degree != result["degree"]:
        raise ValueError("invalid sweep field")

    def evaluate(i, r, points, material, *, stresses, point_cloud):
        xyz, d, eps, sig = (
            s.response(i, u, points, material)
            if full
            else response(
                s.charts[r["column"]],
                *s.spans[i],
                s.coefficients(u, i),
                points,
                material,
            )
        )
        if not stresses:
            return xyz, d
        dev = sig - np.trace(sig, axis1=-1, axis2=-2)[:, None, None] * np.eye(3) / 3
        return eps, sig, np.sqrt(1.5 * np.sum(dev**2, axis=(1, 2)))

    return enumerate(rows), evaluate
