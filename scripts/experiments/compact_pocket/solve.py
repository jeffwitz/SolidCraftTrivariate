"""Singular pocket witness reception on native-body JSON and a v1 traction job."""

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.sparse import save_npz
from iga import (
    F,
    build_analysis_mesh,
    exact_transverse_singular_corners,
    constant_z_boundary_regions,
    assemble_elasticity,
    boundary_global_ids,
    solve_dirichlet,
)
from certificate import certify_parent


def regions_for(entry, data, parents):
    select = entry["select"]
    if select["plane"]["axis"] != 2:
        raise ValueError("witness admits axial plane selections")
    return [
        r
        for r in constant_z_boundary_regions(
            data, parents, F(select["plane"]["coordinate_mm"])
        )
        if any(
            entry["region"] == r and entry["feature"] == select["feature"]
            for entry in data["boundary_regions"]
        )
    ]


def validate_job(job):
    allowed = {
        "schema",
        "material",
        "formulation",
        "order",
        "plan",
        "supports",
        "loads",
    }
    if (
        set(job) != allowed
        or job["schema"] != "solidcraft_mechanical_job_v1"
        or job["formulation"] != "displacement"
    ):
        raise ValueError("unsupported job fields, schema or formulation")
    plan = job["plan"]
    if (
        set(plan) != {"schema", "max_depth", "max_cells", "steps"}
        or plan["schema"] != "adaptive_refinement_plan_v1"
        or plan["steps"]
        or plan["max_depth"] != 0
    ):
        raise ValueError("adaptive plans are outside this witness profile")
    mat = job["material"]
    if set(mat) != {"young_mpa", "poisson"} or not (
        np.isfinite(mat["young_mpa"])
        and mat["young_mpa"] > 0
        and -1 < mat["poisson"] < 0.5
    ):
        raise ValueError("invalid homogeneous elastic material")
    (support,) = job["supports"]
    (load,) = job["loads"]
    if set(support) != {"select", "components"} or sorted(support["components"]) != [
        0,
        1,
        2,
    ]:
        raise ValueError("expected one homogeneous clamp")
    if (
        set(load) != {"select", "vector_mpa"}
        or np.shape(load["vector_mpa"]) != (3,)
        or not np.isfinite(load["vector_mpa"]).all()
    ):
        raise ValueError("expected one constant vector traction")
    for selection in (support["select"], load["select"]):
        if set(selection) != {"feature", "plane"} or set(selection["plane"]) != {
            "axis",
            "coordinate_mm",
        }:
            raise ValueError("expected semantic feature and plane selectors")
    if (
        isinstance(job["order"], bool)
        or not isinstance(job["order"], int)
        or job["order"] < 2
    ):
        raise ValueError("invalid job quadrature")


def run(body, job_path, refinement, order, rule, output, save_stiffness=False):
    data, parents, maps, checks = build_analysis_mesh(body, refinement, verbose=False)
    job = json.loads(job_path.read_text())
    validate_job(job)
    if order is None:
        order = job["order"]
    if order < 2 or refinement < 1:
        raise ValueError("invalid refinement or quadrature")
    corners = {p.id: exact_transverse_singular_corners(p) for p in parents.values()}
    proofs = [
        proof
        for raw in data["parents"]
        for proof in certify_parent(raw, bool(corners[raw["id"]]))
    ]
    (support,) = job["supports"]
    (load,) = job["loads"]
    bottom = regions_for(support, data, parents)
    top = regions_for(load, data, parents)
    if not bottom or not top:
        raise ValueError("empty mechanical selection")

    def key(r):
        return (r["parent"], r["axis"], r["upper"], str(r["domain"]))

    selected = {key(r) for r in top}

    def traction(region, X, area):
        if key(region) in selected:
            return np.linalg.norm(area, axis=1)[:, None] * np.array(load["vector_mpa"])
        return np.zeros_like(area)

    mat = job["material"]
    K, f, signs, _ = assemble_elasticity(
        data,
        parents,
        maps,
        order,
        mat["young_mpa"],
        mat["poisson"],
        boundary_traction=traction,
        singular_corners=corners if rule == "duffy" else {},
    )
    if any(v != 1 for v in signs.values()):
        raise ValueError("unexpected orientation")
    fixed = [
        3 * i + c
        for i in boundary_global_ids(bottom, parents, maps)
        for c in support["components"]
    ]
    u, res, reaction, free = solve_dirichlet(K, f, fixed, np.zeros(len(fixed)))
    external = f.reshape(-1, 3).sum(0)
    balance = np.linalg.norm(
        external + reaction.reshape(-1, 3).sum(0)
    ) / np.linalg.norm(external)
    output.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        output / "fields.npz", u_mm=u, force_n=f, reaction_n=reaction, **maps
    )
    if save_stiffness:
        save_npz(output / "stiffness.npz", K)
    result = dict(
        body_sha256=hashlib.sha256(body.read_bytes()).hexdigest(),
        job_sha256=hashlib.sha256(job_path.read_bytes()).hexdigest(),
        parents=len(parents),
        scalar_dofs=len(u) // 3,
        free_dofs=len(free),
        interfaces=len(checks),
        certificate=proofs,
        rule=rule,
        quadrature=order,
        refinement=refinement,
        energy_n_mm=float(u @ f / 2),
        compliance_n_mm=float(u @ f),
        residual=res,
        relative_force_imbalance=float(balance),
        external_force_n=external.tolist(),
    )
    (output / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(output, result["energy_n_mm"], res, balance, flush=True)
    if res > 1e-8 or balance > 1e-8:
        raise ValueError("solve failed the frozen residual or balance gate")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("body", "job", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--refinement", type=int, default=1)
    parser.add_argument(
        "--order", type=int, help="explicit quadrature override for sensitivity studies"
    )
    parser.add_argument("--save-stiffness", action="store_true")
    parser.add_argument("--rule", choices=["tensor", "duffy"], default="duffy")
    a = parser.parse_args()
    run(a.body, a.job, a.refinement, a.order, a.rule, a.output, a.save_stiffness)
