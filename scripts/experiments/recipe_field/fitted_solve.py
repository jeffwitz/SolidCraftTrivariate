"""Fresh traction marking and fitted THB elasticity on an audited hex stream."""

import json
import numpy as np
import graded
import elastic
from jumps import indicators
from maps import Field
from profiles import require
from space import Space, marks


def physics(job):
    m = job["material"]
    require(
        set(m) == {"young_mpa", "poisson"}
        and all(type(x) in (float, int) for x in m.values()),
        "invalid material",
    )
    e, nu = m["young_mpa"], m["poisson"]
    require(e > 0 and -1 < nu < 0.5, "isotropic material")
    mu = e / (2 * (1 + nu))
    lame = 2 * mu * nu / (1 - 2 * nu), mu
    require(
        job["supports"] == [dict(components=[0, 1, 2], select=dict(feature="start"))],
        "clamp the complete start face",
    )
    (load,) = job["loads"]
    require(load["select"] == dict(feature="end"), "load the complete end face")
    require(
        set(load) == {"select", "vector_mpa"}
        and all(type(x) in (float, int) for x in load["vector_mpa"]),
        "complete constant vector required",
    )
    traction = np.asarray(load["vector_mpa"], dtype=float)
    require(
        traction.shape == (3,)
        and np.linalg.norm(traction) > 0
        and np.isfinite(traction).all()
        and np.isfinite(lame).all(),
        "material or traction",
    )
    return lame, traction


def equilibrium(info, audit, traction):
    require(
        info["imbalance"] < 1e-8 and info["residual"] < 1e-8 and info["energy"] > 0,
        "fitted equilibrium",
    )
    require(abs(info["volume"] / audit["volume"] - 1) < 1e-4, "integrated volume")
    require(abs(info["area"] / audit["top_area"] - 1) < 1e-4, "top area")
    target = traction * info["area"]
    require(
        np.linalg.norm(info["force"] - target) < 1e-8 * np.linalg.norm(target),
        "traction resultant",
    )


def step(mesh, audit, levels, order, physics, out, tag, cache=None):
    lame, traction = physics
    space = Space(mesh, levels)
    print(tag, space.nfree, "free DOFs", space.spans, "THB spans", flush=True)
    u, info = elastic.solve(space, order, lame=lame, traction=traction, cache=cache)
    equilibrium(info, audit, traction)
    require(np.isfinite(u).all() and not u[~space.free].any(), "displacement or clamp")
    field = Field(space, u, lame)
    scores, jump = indicators(field)
    info.update(order=order, jump=jump, geometry_sha256=audit["sha256"])
    print(tag, info, flush=True)
    (out / (tag + ".json")).write_text(
        json.dumps(info, indent=2, allow_nan=False) + "\n"
    )
    np.savez_compressed(out / (tag + ".npz"), u=u, levels=levels, indicator=scores)
    return field, info, scores


def adapt(mesh, audit, parameters, out, depth, cache=None):
    levels = marks(mesh)
    if depth < 2:
        return depth * levels
    _, _, scores = step(mesh, audit, levels, 4, parameters, out, "marking", cache)
    active = np.flatnonzero(levels)
    chosen = active[np.argsort(-scores[active], kind="stable")[:160]]
    levels[chosen] = 2
    if depth == 3:
        levels, report = graded.plan(mesh, levels)
        (out / "grading.json").write_text(
            json.dumps(report, indent=2, allow_nan=False) + "\n"
        )
    return levels


def solve(mesh, audit, job, depth, out, *, cache=None):
    require(depth in range(4) and job["order"] in (4, 6), "L0 to L3, Gauss 4 or 6")
    parameters = physics(job)
    levels = adapt(mesh, audit, parameters, out, depth, cache)
    field, info, _ = step(
        mesh, audit, levels, job["order"], parameters, out, "solution", cache
    )
    return field, info
