"""Select certified recipe or immersed splines before assembly."""

import hashlib
import json
import os
import math
from pathlib import Path
import subprocess
import sys

BASIS = "physical_q2_c1"
ROOT = Path(__file__).resolve().parents[1]


def physical_environment(env):
    """Probe the optional native ABI in isolation, before loading a model."""
    mode = env.get("SCT_THB_DIRECT", "auto")
    if mode not in ("auto", "scipy", "mkl"):
        raise ValueError("SCT_THB_DIRECT must be auto, scipy or mkl")
    portable = dict(env, SCT_THB_DIRECT="scipy")
    if mode == "scipy":
        return portable, "explicit scipy"
    available = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
    threads = int(env.get("SCT_THB_THREADS", "4"))
    if threads < 1:
        raise ValueError("SCT_THB_THREADS must be positive")
    count = str(min(threads, available))
    trial = dict(env, SCT_THB_DIRECT="mkl", MKL_NUM_THREADS=count,
                 OMP_NUM_THREADS=count, MKL_INTERFACE_LAYER="LP64",
                 MKL_THREADING_LAYER="GNU")
    probe = ROOT / "scripts/experiments/sparse_spd.py"
    if not sys.platform.startswith("linux"):
        reason = "LP64 probe requires Linux"
    elif env.get("MKL_INTERFACE_LAYER", "LP64").upper() != "LP64":
        reason = "incompatible MKL_INTERFACE_LAYER"
    else:
        try:
            proc = subprocess.run([sys.executable, probe], env=trial, capture_output=True,
                                  text=True, timeout=10)
        except (OSError, subprocess.TimeoutExpired) as error:
            reason = str(error)
        else:
            if proc.returncode == 0 and proc.stdout.strip() == "SCT-LP64-OK":
                return trial, f"PARDISO LP64, thread limit {count}"
            reason = proc.stderr.strip().splitlines()[-1:] or [f"probe exit {proc.returncode}"]
            reason = reason[0][:240]
    if mode == "mkl":
        raise ValueError(f"Requested PARDISO unavailable: {reason}")
    return portable, f"using scipy, PARDISO unavailable: {reason}"


def backend(thb=False, adaptive=False, integration=False, indicator=False):
    path = sys.path.copy()
    sys.path.insert(0, str(ROOT / "scripts/experiments"))
    try:
        import physical_grid
        if indicator:
            import physical_indicator
            return physical_indicator
        if integration:
            import physical_thb_integration
            return physical_thb_integration
        if adaptive:
            import physical_adapt
            return physical_adapt
        if thb:
            import physical_thb
            return physical_thb
    finally:
        sys.path[:] = path
    return physical_grid


def read_checked(result, feature, job):
    if result["inputs"] != {
        key: hashlib.sha256(Path(path).read_bytes()).hexdigest()
        for key, path in (("feature", feature), ("job", job))
    }:
        raise ValueError(
            "Geometry or mechanical job changed after the physical C1 solve."
        )
    if "thb" in result:
        backend(thb=True)
    return backend().sampler(result)


def evaluator(result, feature, job):
    sample = read_checked(result, feature, job)

    def evaluate(parent, c, x, material, *, stresses, point_cloud, trace=False):
        import numpy as np

        xyz, u, s, j = sample(c, x, material)
        if trace:
            return xyz, u, s, j
        if not stresses:
            return xyz, u
        nu = material["poisson"]
        hydro = np.trace(s, axis1=1, axis2=2)[:, None, None] * np.eye(3)
        eps = ((1 + nu) * s - nu * hydro) / material["young_mpa"]
        return eps, s, np.sqrt(1.5 * ((s - hydro / 3) ** 2).sum((1, 2)))

    return evaluate


def run(feature, job, out, certifier, levels=None, max_dofs=None, schedule="adaptive"):
    from native_analysis.traction_jump import face_pairs

    def read(path):
        data = path.read_bytes()
        return json.loads(data), hashlib.sha256(data).hexdigest(), data

    model, model_hash, raw = read(feature)
    problem, job_hash, _ = read(job)
    if (
        set(problem)
        != {"schema", "material", "formulation", "order", "plan", "supports", "loads"}
        or problem["schema"] != "solidcraft_mechanical_job_v1"
    ):
        raise ValueError("Expected a complete mechanical job v1.")
    budget = problem["plan"]["max_cells"]
    order = problem["order"]
    if (
        type(budget) is not int
        or budget <= 0
        or type(order) is not int
        or not 1 <= order <= 32
        or problem["plan"]["schema"] != "adaptive_refinement_plan_v1"
        or set(problem["plan"]) != {"schema", "max_depth", "max_cells", "steps"}
        or type(problem["plan"]["max_depth"]) is not int
        or problem["plan"]["max_depth"] < 0
        or problem["plan"]["steps"] != []
    ):
        raise ValueError("Invalid integration budget or quadrature order.")
    supports, loads = problem["supports"], problem["loads"]
    if (
        len(supports) != 1
        or len(loads) != 1
        or supports[0]["components"] != [0, 1, 2]
        or any(set(x["select"]) != {"feature"} for x in supports + loads)
        or order < 4
    ):
        return (
            "Physical C1 requires one complete clamp, one feature load and order >= 4."
        )
    if (
        set(supports[0]) != {"components", "select"}
        or set(loads[0]) != {"select", "vector_mpa"}
        or len(loads[0]["vector_mpa"]) != 3
    ):
        raise ValueError("Expected a homogeneous clamp and a three-component traction.")
    mat = problem["material"]
    if set(mat) != {"young_mpa", "poisson"} or not all(
        type(x) in (float, int) and math.isfinite(x)
        for x in (*mat.values(), *loads[0]["vector_mpa"])
    ):
        raise ValueError("Expected finite elastic constants and traction components.")
    preference = os.environ.get("SCT_PREPARATION", "auto")
    sweep_reason = None
    if levels is None and preference != "immersed":
        from native_analysis import recipe_driver
        try:
            space = recipe_driver.prepare(raw, problem, certifier)
        except recipe_driver.OutsideRecipe as error:
            if preference == "recipe" or "body" not in model:
                return str(error)
            sweep_reason = str(error)
        else:
            # Never reinterpret a solver or export error as a refusal.
            inputs = dict(feature=model_hash, job=job_hash)
            return recipe_driver.run(space, problem, inputs, out, feature, job)
    grid = backend()
    plan = subprocess.check_output([certifier, feature, str(budget)], text=True)
    cells = [json.loads(line) for line in plan.splitlines()]
    body = model["body"]
    mode = os.environ.get("SCT_THB_MOMENTS", "rust")
    if mode not in ("rust", "numpy"):
        raise ValueError("SCT_THB_MOMENTS must be rust or numpy")
    kernel = certifier if mode == "rust" else None
    try:
        if max_dofs is not None:
            result = backend(adaptive=True).solve(
                body, cells, problem, None, order, levels, max_dofs, kernel=kernel, schedule=schedule
            )
        elif levels is None:
            from functools import partial
            volume = grid.moments if kernel is None else partial(
                backend(integration=True).uniform_moments, kernel=kernel
            )
            result = grid.solve(body, cells, problem, None, order, 0.01, volume_rule=volume, diagnostics=backend(indicator=True))
        else:
            result = backend(thb=True).solve(
                body, cells, problem, None, order, levels, kernel=kernel, diagnostics=backend(indicator=True)
            )
    except grid.OutsideProfile as error:
        return str(error)
    pairs = list(face_pairs(body, cells))
    mkl = os.environ.get("SCT_THB_DIRECT") == "mkl"
    result.update(
        engine="Rust certification + SciPy" + (" + PARDISO" if mkl else ""),
        linear_solver=os.environ.get("SCT_THB_DIRECT", "scipy"),
        linear_thread_limit=int(os.environ.get("MKL_NUM_THREADS", "1")),
        field_basis=BASIS,
        continuity="auto",
        c1_faces=len(pairs),
        c1_interparent_faces=sum(int(x[-1]) for x in pairs),
        c0_only_faces=0,
        independent_scalar_dofs=result["free_dofs"] // 3,
        analysis_subdivisions=1,
        analysis_h_level=0,
        target_relative_residual=1e-8,
        inputs=dict(feature=model_hash, job=job_hash),
    )
    if sweep_reason:
        result["recipe_unavailable"] = sweep_reason
    read_checked(result, feature, job)
    (out / "result.json").write_text(json.dumps(result, allow_nan=False))
    return None


if __name__ == "__main__":
    reason = run(*map(Path, sys.argv[1:5]), *map(int, sys.argv[5:7]), *sys.argv[7:])
    if reason:
        print(reason)
        sys.exit(3)
