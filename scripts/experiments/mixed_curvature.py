"""Transverse THB driven by the exposed walls of an exact mixed sweep."""

from collections import defaultdict
from itertools import pairwise
from time import monotonic

import numpy as np
from scipy.interpolate import BPoly
from scipy.spatial import cKDTree

from mixed_cover import lower
from mixed_sections import bounds, frame
import physical_hierarchy as hi
import physical_thb as mech
from physical_thb_space import supported


def walls(model):
    """Cancel shared material intervals on each exact (sweep, height) graph."""
    events = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    for section in model["sections"]:
        x, y, Y, z, Z = map(tuple, section)
        if not lower(y, Y) or not lower(z, Z):
            raise ValueError("unproved sweep bounds")
        for side, rail in enumerate((z, Z)):
            edges = events[x, rail]
            edges[y][side] += 1
            edges[Y][side] -= 1
    for (x, z), edges in sorted(events.items()):
        cuts = sorted(edges)
        count = np.zeros(2, int)
        spans = []
        for lo, hi_y in pairwise(cuts):
            if not lower(lo, hi_y):
                raise ValueError("unordered depth endpoints")
            count += edges[lo]
            if np.any((count < 0) | (count > 1)):
                raise ValueError("non-simple wall incidence")
            sign = count[1] - count[0]
            if sign:
                if spans and spans[-1][1:] == (lo, sign):
                    lo = spans.pop()[0]
                spans.append((lo, hi_y, sign))
        for lo, hi_y, sign in spans:
            yield x, z, lo, hi_y, sign


def bends(model, f):
    """Sample signed normal curvature without fitting circles to short arcs."""
    pitch = min(f["h"][::2])
    lo = bounds(model)[0]
    for x, z, y, Y, sign in walls(model):
        # Subtract exact offsets before floating conversion.
        ctrl = np.array(
            [
                np.array(row, object) - lo[k]
                for row, k in zip((x, z, y, Y), (0, 2, 1, 1))
            ],
            float,
        ).T
        length = np.linalg.norm(np.diff(ctrl[:, :2], axis=0), axis=1).sum()
        n = max(32, int(np.ceil(64 * length / pitch)))
        if n > 100000:
            raise ValueError("wall sampling budget exceeded")
        poly = BPoly(ctrl[:, None, :], [0.0, 1.0])
        t = (np.arange(n) + 0.5) / n
        xz = poly(t)
        dx, dz = poly(t, nu=1)[:, :2].T
        ddx, ddz = poly(t, nu=2)[:, :2].T
        speed = np.hypot(dx, dz)
        if np.any(speed <= 0):
            raise ValueError("degenerate wall tangent")
        k = sign * (dx * ddz - dz * ddx) / speed**3
        nx, nz = sign * (-dz) / speed, sign * dx / speed
        # Same noise screen as the existing transverse marking heuristic.
        use = k * pitch > 1e-6
        if np.any(use):
            yield np.column_stack((xz, k, nx, nz))[use]


def traction_weights(f, marks, pilot, job):
    """Depth RMS of free-wall traction normalized by the applied pressure."""
    evaluate = mech.evaluator(pilot)
    load = np.linalg.norm(job["loads"][0]["vector_mpa"])
    nodes, weights = np.polynomial.legendre.leggauss(5)
    error = np.zeros(len(marks))
    x, z, y, Y, k, nx, nz = marks.T
    normal = np.column_stack((nx, np.zeros_like(nx), nz)) @ f["axes"].T
    for t, w in zip(nodes, weights, strict=True):
        p = np.column_stack((x, (y + Y + t * (Y - y)) / 2, z))
        xyz = f["origin"] + p @ f["axes"].T
        for i in range(0, len(xyz), 8192):
            sl = slice(i, i + 8192)
            _, stress = evaluate(xyz[sl], job["material"])
            traction = np.einsum("ijk,ik->ij", stress, normal[sl])
            error[sl] += w / 2 * np.sum(traction**2, axis=1)
    residual = np.sqrt(error) / load
    if not np.isfinite(residual).all():
        raise ValueError("nonfinite pilot")
    # Keep a geometric floor. A coarse field can miss a narrow concentration.
    return np.sqrt(1 + np.minimum(residual, 3)), residual


def transverse(f, marks, weights, depth, angle, graded=False):
    """Sample curvature in units of the parent pitch and keep a support halo."""
    h = f["h"][::2]
    region = np.ones(f["n"][::2], bool)
    masks = [region]
    for d in range(depth):
        size = h / (2**d)
        selected = (
            marks[:, 4] * weights * min(size) > angle
            if graded or d >= 2
            else np.ones(len(marks), bool)
        )
        if not selected.any():
            break
        tree = cKDTree(marks[selected, :2] / size)
        cells = np.argwhere(region)
        distance = tree.query(cells + 0.5)[0]
        cover = np.zeros_like(region)
        cover[tuple(cells[distance <= (2.4 if graded or d < 2 else 3.0)].T)] = True
        cover[:, :2] = cover[:, :2].any(axis=1, keepdims=True)
        if not cover.any():
            break
        if np.any(cover & ~region):
            raise ValueError("unpaired clamp refinement")
        if cover.size * 4 * int(f["n"][1]) > 24000000:
            raise ValueError("THB lookup budget exceeded")
        region = hi.split(cover, [2, 2])
        masks.append(region)
    return masks


def dimensions(masks, ny):
    """Count all Q2 sites except the clamp pairs, before cutting by material."""
    leaf = sites = 0
    for i, area in enumerate(masks):
        used = supported(area)
        count = int(area.sum())
        if i + 1 < len(masks):
            finer = masks[i + 1][::2, ::2]
            count -= int(finer.sum())
            used &= ~supported(finer)
        sites += int(used[:, 1:].sum())
        leaf += count
    return leaf * ny, 3 * sites * (ny + 2)


def graded_plan(f, marks, weights, depth, budget):
    """Use the angular scale at every level, including the first one."""

    def attempt(step):
        angle = 0.12 * 2 ** (step / 8)
        m = transverse(f, marks, weights, depth, angle, True)
        count, cost = dimensions(m, int(f["n"][1]))
        if cost <= budget and count <= 80000:
            return m, count, cost, angle

    result = attempt(0)
    if result is not None:
        for i in range(1, 9):
            finer = attempt(-i)
            if finer is None:
                break
            result = finer
        return result
    for i in range(1, 65):
        result = attempt(i)
        if result is not None:
            return result
    raise ValueError("insufficient THB budget")


def plan(f, marks, weights, depth, budget, graded=False):
    # Raise the angular threshold only when the uncut upper bound is too large.
    # This screening uses neither volume quadrature nor a mechanical solution.
    if graded:
        masks, leaves, bound, angle = graded_plan(f, marks, weights, depth, budget)
    else:
        for step in range(32):
            angle = 0.12 * 2 ** (step / 4)
            masks = transverse(f, marks, weights, depth, angle)
            leaves, bound = dimensions(masks, int(f["n"][1]))
            if bound <= budget and leaves <= 80000:
                break
            if len(masks) <= 3:
                raise ValueError("insufficient budget for curvature pilot")
        else:
            raise ValueError("insufficient THB budget")
    if len(masks) < 2:
        raise ValueError("no wall refinement")
    m = [
        np.broadcast_to(a[:, None, :], (a.shape[0], f["n"][1], a.shape[1]))
        for a in masks
    ]
    lay = hi.leaves(m)
    return (f, m, lay), dict(
        angle=angle, site_bound=bound, levels=len(m) - 1, leaves=leaves
    )


def setup(model, count, depth, budget):
    if not 1 <= depth <= 6 or not 3 <= count <= 128 or budget <= 0:
        raise ValueError("invalid automatic grid request")
    f = frame(model, count)
    if int(np.prod(f["n"])) > 80000:
        raise ValueError("initial grid exceeds leaf budget")
    curves = list(bends(model, f))
    if not curves:
        raise ValueError("no exposed concave lateral wall")
    return f, np.vstack(curves)


def solve(
    model,
    job,
    count,
    depth,
    budget,
    *,
    pilot=False,
    graded=False,
    kernel=None,
    order=23,
    cancel=True,
):
    from mixed_physical import integrate, check_job

    check_job(job)
    start = monotonic()
    f, marks = setup(model, count, depth, budget)
    weights = np.ones(len(marks))
    meta = dict(
        mode="graded" if graded else ("pilot" if pilot else "curvature"),
        markers=len(marks),
        max_curvature=float(marks[:, 4].max()),
    )
    if pilot and graded:
        raise ValueError("select either pilot or graded")
    if pilot and depth <= 2:
        raise ValueError("pilot requires more than two levels")
    for is_pilot in [True, False] if pilot else [False]:
        t = monotonic()
        grid, info = plan(f, marks, weights, 2 if is_pilot else depth, budget, graded)
        t1 = monotonic()
        M, F, stats = integrate(model, grid, shortcut=False, cancel=cancel, order=order)
        t2 = monotonic()
        field = mech.compute(
            *grid,
            job,
            M,
            F,
            stats["section_stations"],
            order,
            0.001,
            t,
            max_dofs=budget,
            kernel=kernel,
        )
        if field["free_dofs"] > info["site_bound"] or stats["leaves"] != info["leaves"]:
            raise ValueError("inconsistent THB budget")
        info.update(
            dofs=field["free_dofs"],
            planning_s=t1 - t,
            integration_s=t2 - t1,
            assembly_solve_s=monotonic() - t2,
            stations=stats["section_stations"],
        )
        if is_pilot:
            weights, residual = traction_weights(f, marks, field, job)
            info.update(
                max_relative_traction=float(residual.max()), seconds=monotonic() - t
            )
            meta["pilot"] = info
    for k in ("order", "load_order", "samples"):
        field.pop(k)
    field.update(
        stats,
        automatic=dict(meta, final=info),
        quadrature=f"mixed section primitives, {order}-point sweep and angular rules",
        seconds=monotonic() - start,
    )
    return field
