"""Experimental Q2/THB solve on native sweeps or their derived cubic nets."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
import json
from pathlib import Path
import subprocess
import sys
from time import monotonic

import numpy as np
from mixed_sections import frame, level, read
from mixed_cover import compact
import physical_hierarchy as hierarchy
import physical_thb as mech


def check_job(job):
    (support,) = job["supports"]
    (load,) = job["loads"]
    material = job["material"]
    if (
        job["formulation"] != "displacement"
        or type(job["order"]) is not int
        or not 1 <= job["order"] <= 23
        or job["plan"]["steps"]
        or support["components"] != [0, 1, 2]
        or support["select"] != {"feature": "start"}
        or load["select"] != {"feature": "end"}
        or len(load["vector_mpa"]) != 3
        or not np.isfinite(load["vector_mpa"]).all()
        or not np.linalg.norm(load["vector_mpa"])
        or not (
            np.isfinite(material["young_mpa"])
            and material["young_mpa"] > 0
            and -1 < material["poisson"] < 0.5
        )
    ):
        raise ValueError(
            "require full start clamp, constant end traction and one isotropic material"
        )


def grids(model, count, local):
    f = frame(model, count)
    if int(np.prod(f["n"], dtype=object)) * (8 if local else 1) > 250000:
        raise ValueError("mixed integration workspace budget")
    masks = [np.ones(f["n"], bool)]
    if local:
        centres = (np.arange(f["n"][0]) + 0.5) / f["n"][0]
        marked = masks[0] & ((centres >= 0.25) & (centres <= 0.75))[:, None, None]
        masks.append(hierarchy.split(marked, [2, 2, 2]))
    return f, masks, hierarchy.leaves(masks)


def integrate(model, grid, shortcut=True, *, cancel=False, order=23):
    cover = compact(model) if cancel else model
    f, masks, lay = grid
    M, F, samples, full = [], [], 0, 0
    for m, rows in zip(masks, lay["rows"]):
        v, b, s, g = level(model, np.array(m.shape), rows, shortcut, order, cover=cover)
        M.append(v)
        F.append(b)
        samples += s
        full += g
    frac = np.concatenate(
        [m[:, 0] * scale.prod() / f["h"].prod() for m, scale in zip(M, lay["scales"])]
    )
    total = sum(m[:, 0].sum() for m in M)
    error = abs(total / model["volume"] - 1)
    if not (
        error <= 1.0e-10
        and frac.min() >= -1.0e-10
        and frac.max() <= 1 + 1.0e-10
        and all(np.isfinite(a).all() for a in M + F)
    ):
        raise ValueError(f"volume check {error} range {frac.min()}..{frac.max()}")
    return (
        M,
        F,
        dict(
            volume_mm3=total,
            relative_volume_error=error,
            area_mm2=sum(a.sum() for a in F),
            leaves=len(frac),
            certified_full=full,
            section_stations=samples,
            cancelled_dividers=cancel,
            sweep_regions=len(cover["sections"]),
            angular_regions=len(cover["caps"]),
        ),
    )


def solve(grid, integrals, job):
    check_job(job)
    f, masks, lay = grid
    M, F, stats = integrals
    with redirect_stdout(sys.stderr):
        result = mech.compute(
            f, masks, lay, job, M, F, stats["section_stations"], 23, 0.001, monotonic()
        )
    # Physical solver labels for ordinary panels do not describe the section rule.
    for k in ("order", "load_order", "samples"):
        result.pop(k)
    result["quadrature"] = "mixed section primitives, 23-point sweep and angular rules"
    result.update(stats)
    return result


def probes(model):
    points = []
    for a in model["sections"]:
        x, y, Y, z, Z = np.array(a, float) @ np.array([1, 3, 3, 1]) / 8
        points.append([x, (y + Y) / 2, (z + Z) / 2])
    for g in model["caps"]:
        z, Z, _, _, x, X, _, _, y, Y = np.array(g, float)
        points.append([(x + X) / 2, (y + Y) / 2, (z + Z) / 2])
    return model["origin"] + np.array(points) @ model["axes"].T


def extract(exe, path, route, raw=False):
    args = (
        [exe, path]
        + {
            "partial": ["--partial"],
            "strips": ["--strips"],
            "direct": [],
            "compatible": ["--compatible"],
        }[route]
        + ["--raw"] * raw
    )
    return read(iter(subprocess.check_output(args, text=True).splitlines()))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("history", type=Path)
    parser.add_argument("job", type=Path)
    parser.add_argument("--kernel", type=Path, required=True)
    parser.add_argument(
        "--route",
        choices=("partial", "strips", "direct", "compatible"),
        default="partial",
    )
    parser.add_argument(
        "--local", action="store_true", help="split the central half of the sweep once"
    )
    parser.add_argument(
        "--cancel-dividers",
        action="store_true",
        help="regroup equal-material sections before quadrature (exact shared rails only)",
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--separate-supports",
        action="store_true",
        help="solve independent material components (SymPy, summary only)",
    )
    mode.add_argument(
        "--audit-supports",
        action="store_true",
        help="report disconnected supports before extension (requires SymPy, unchanged solve)",
    )
    mode.add_argument(
        "--auto-thb",
        choices=("curvature", "pilot", "graded"),
        help="refine exposed lateral walls, optionally use one traction pilot",
    )
    parser.add_argument("--depth", type=int)
    parser.add_argument("--max-dofs", type=int)
    parser.add_argument(
        "--grid-kernel", type=Path, help="physical-grid-cells for Rust assembly"
    )
    parser.add_argument("--count", type=int)
    parser.add_argument("--output", type=Path, required=True)
    a = parser.parse_args()
    job = json.loads(a.job.read_text())
    check_job(job)
    model = extract(a.kernel, a.history, a.route)
    if a.auto_thb:
        from mixed_curvature import solve as automatic

        if a.local or a.route not in ("strips", "partial"):
            parser.error("automatic THB needs partial or strips and replaces --local")
        result = automatic(
            model,
            job,
            21 if a.count is None else a.count,
            5 if a.depth is None else a.depth,
            65000 if a.max_dofs is None else a.max_dofs,
            pilot=a.auto_thb == "pilot",
            graded=a.auto_thb == "graded",
            kernel=a.grid_kernel,
            cancel=a.cancel_dividers,
        )
    else:
        if a.grid_kernel or a.depth is not None or a.max_dofs is not None:
            parser.error("THB options require --auto-thb")
        g = grids(model, 9 if a.count is None else a.count, a.local)
    if a.audit_supports:
        from mixed_connectivity import audit

        report = audit(model, g)
        print("Support connectivity before extension:", report, file=sys.stderr)
        if report["split_columns"]:
            print(
                "Warning: disconnected material shares trial coefficients in this solve.",
                file=sys.stderr,
            )
    if a.separate_supports:
        from mixed_separated import prepare, solve_components

        result, _ = solve_components(prepare(model, g, a.cancel_dividers), job)
        result["independent_copies"] = True
        print(
            "Component solve summary only. Standard grid export cannot encode separate branches.",
            file=sys.stderr,
        )
    elif not a.auto_thb:
        result = solve(g, integrate(model, g, cancel=a.cancel_dividers), job)
    if a.audit_supports:
        result["support_connectivity"] = dict(report, independent_copies=False)
    result.update(
        elements=model["count"], route=a.route, source_partial_joins=model["partial"]
    )
    with a.output.open("x") as out:
        json.dump(result, out, allow_nan=False)
    print(
        json.dumps(
            {k: v for k, v in result.items() if k not in ("coefficients", "thb")},
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
