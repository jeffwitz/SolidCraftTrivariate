"""One isolated fitted solve. Input revision and job belong to a fresh run."""

import argparse
from contextlib import nullcontext
import os
from pathlib import Path
from time import perf_counter

from fitted_rebuild import rebuild
from fitted_solve import physics, solve
from fitted_view import grid
from native_fieldcraft_archive import export_archive, sha256
from native_result_view import write_grid
from native_simulation_bridge import read_json, write_json
from profiles import require


def inputs(job, level):
    require(
        set(job)
        == {"schema", "formulation", "order", "material", "plan", "supports", "loads"}
        and job["schema"] == "solidcraft_mechanical_job_v1"
        and job["formulation"] == "displacement"
        and type(level) is int
        and level in range(4)
        and type(job["order"]) is int
        and job["order"] in (4, 6),
        "Expected a displacement job, L0 to L3, Gauss 4 or 6",
    )
    plan = job["plan"]
    limit = plan["max_cells"]
    require(
        type(limit) is int
        and limit > 0
        and plan
        == dict(
            schema="adaptive_refinement_plan_v1", max_cells=limit, max_depth=0, steps=[]
        ),
        "No independent refinement plan on a fitted THB study",
    )
    physics(job)
    return limit


def publish(root, level, study_id, cli, field, info, audit, seconds):
    mesh = grid(field)
    require(mesh.GetNumberOfCells() == info["spans"], "incomplete THB display")
    stem = f"IGA-THB-L{level}-{root.name}"
    vtu = root / (stem + ".vtu")
    write_grid(mesh, vtu)
    feature = root / "feature.json"
    receipt = dict(
        uuid=read_json(feature)["uuid"],
        revision="sha256:" + sha256(feature),
        body_digest=audit["body_digest"],
        study_id=study_id,
        job_sha256=sha256(root / "job.json"),
        geometry_sha256=audit["sha256"],
        coefficients_sha256=sha256(root / "solution.npz"),
        source_vtu_sha256=sha256(vtu),
        engine="fitted-thb",
        field="affine-corrected Q2",
        field_basis="recipe_fitted_thb",
        continuity="C0 macro traces",
        fitted_level=level,
        hexes=audit["hexes"],
        thb_spans=info["spans"],
        free_dofs=info["free"],
        relative_residual=info["residual"],
        reactions_n=info["reaction"],
        energy_n_mm=info["energy"],
        simulation_seconds=seconds,
        jump_rms_mpa=info["jump"]["rms_mpa"],
        vtu=str(vtu),
        display_version=2,
    )
    if audit.get("source"):
        receipt.update(
            native_parents=audit["parents"], step_sha256=audit["step_sha256"]
        )
    archive = root / (stem + ".fieldcraft")
    export_archive(vtu, receipt, cli, archive, raw_stress=True)
    receipt.update(fieldcraft_archive=str(archive), archive_sha256=sha256(archive))
    write_json(root / "fitted.json", receipt)
    return receipt


def run(root, level, study_id, cli):
    start = perf_counter()
    model, job_path = root / "feature.json", root / "job.json"
    before = sha256(model), sha256(job_path)
    job = read_json(job_path)
    limit = inputs(job, level)
    mesh, audit = rebuild(root, read_json(model))
    require(audit["hexes"] <= limit, "fitted macro cell budget exceeded")
    reuse = os.getenv("SCT_THB_REUSE", "0")
    require(reuse in ("0", "1"), "SCT_THB_REUSE must be 0 or 1")
    storage = nullcontext()
    if reuse == "1":
        require(audit.get("source"), "Assembly reuse needs a shared native study")
        from assembly_store import worker_store

        storage = worker_store()
    with storage as cache:
        field, info = solve(mesh, audit, job, level, root, cache=cache)
        require(
            before == (sha256(model), sha256(job_path)), "study changed during solve"
        )
        publish(root, level, study_id, cli, field, info, audit, perf_counter() - start)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("level", type=int)
    p.add_argument("study_id")
    p.add_argument("cli", type=Path)
    a = p.parse_args()
    run(a.folder.resolve(), a.level, a.study_id, a.cli)
