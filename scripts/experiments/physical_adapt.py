"""Geometry pilot followed by equilibrium-driven physical THB refinement."""

from time import monotonic
import os
import sys
import numpy as np
from scipy.ndimage import maximum_filter
import physical_thb as mech
import physical_hierarchy as hi
from physical_thb_space import NoSweep
from physical_thb_integration import volume_pilots, volume_rule, product_rule
from physical_indicator import bulk_mark, skin, estimate


def expand(masks, lay, eta, curved, limit, theta=0.5, *, transverse=3):
    """Refine the bulk set, close the clamp pairs and retain complete supports."""
    depth = lay["levels"]
    selected = bulk_mark(eta, theta)
    take = depth[selected] < limit
    log = dict(marked=len(selected), at_depth_limit=int((~take).sum()))
    result = [masks[0]]
    added = 0
    for level, area in enumerate(masks[:limit]):
        points = lay["rows"][level][
            selected[depth[selected] == level] - lay["offsets"][level]
        ]
        k = np.array([1 if curved and level < transverse else 2, 2, 2])
        if level + 1 < len(masks):
            old = hi.parents(masks[level + 1], k)
        else:
            old = np.zeros_like(area)
        chosen = np.zeros_like(area)
        chosen[tuple(points.T)] = True
        band = maximum_filter(chosen, size=3, mode="constant") & area
        cover = old | band
        added += np.count_nonzero(band & ~old)
        if level + 1 < len(curved) and level < transverse:
            cover |= curved[level + 1][None, ::2, ::2] & area
        cover[:, :, :2] = cover[:, :, :2].any(axis=2, keepdims=True)
        if not cover.any():
            break
        if area.size * np.prod(k) > 24000000:
            raise LeafBudget("THB lookup budget exceeded")
        if result[-1].shape != area.shape or np.any(cover & ~result[-1]):
            raise ValueError("lost THB nesting")
        result.append(hi.split(cover, k))
    log["mechanical_band"] = int(added)
    return result, log


def spatial_seed(frame, probes):
    """Mark close sheets, rapid normal changes and support or load transitions."""
    from scipy.spatial import cKDTree

    x, n = probes[:, :3], probes[:, 3:6]
    h = min(frame["h"])
    # Thin the pilot cloud in the clamp frame before finding neighbours.
    p = (x - frame["origin"]) @ frame["axes"] / h
    _, idx = np.unique(np.rint(p * 8), axis=0, return_index=True)
    loc = p[idx]
    loaded = np.any(probes[idx, 7:] != 0, axis=1)
    if len(loc) < 2:
        raise ValueError("insufficient free surface samples")
    dist, k = cKDTree(loc).query(loc, k=min(len(loc), 64))
    normal = np.einsum("ni,nki->nk", n[idx], n[idx][k])
    # Opposite normals include close faces separated by void or material.
    strong = (normal < 0.85) | (loaded[:, None] != loaded[k])
    picked = np.any((dist < 0.8) & strong, axis=1) | (loc[:, 2] < 0.25)
    chosen = np.zeros(frame["n"], bool)
    ids, _ = mech.pg.locate(frame, x[idx[picked]])
    chosen[tuple(ids.T)] = True
    chosen = maximum_filter(chosen, size=3, mode="constant")
    chosen[:, :, :2] = chosen[:, :, :2].any(axis=2, keepdims=True)
    return chosen


def initial(body, cells, job, frame, depth, *, predict=False):
    try:
        marks = mech.sweep_markers(body, cells, job, frame)
    except NoSweep:
        marks = None
    probes = skin(body, cells, job, frame)
    if marks is None:
        cover = spatial_seed(frame, probes)
        masks = [np.ones(frame["n"], bool)]
        if cover.any():
            masks.append(hi.split(cover, (2, 2, 2)))
        return masks, [], probes
    curved = mech.regions(frame, marks, depth if predict else min(depth, 3))
    masks = [
        np.broadcast_to(a, (frame["n"][0], *a.shape)).copy()
        for a in curved[: min(depth, 2) + 1]
    ]
    return masks, curved, probes


def predicted_seed(masks, curved, levels):
    """Use only complete transverse bands. Keep one step for equilibrium marks."""
    if levels <= 3 or len(curved) != levels + 1:
        return None
    width = masks[0].shape[0]
    if width * curved[-1].size > 24000000:
        return None
    # Each transverse split replaces one leaf by four. Bound the workspace
    # before broadcasting the bands over the sweep.
    splits = sum(np.count_nonzero(a) // 4 for a in curved[1:])
    if masks[0].size + 3 * width * splits > 80000:
        return None
    return [
        *masks,
        *(np.broadcast_to(a, (width, *a.shape)) for a in curved[len(masks) : -1]),
    ]


def changes(previous, current, w):
    """Relative variations, including unsmoothed stresses at fixed wall stations."""

    def weighted(a):
        return np.linalg.norm(np.sqrt(w)[:, None] * a.reshape(len(w), -1))

    def ratio(a, b):
        return float(a / b) if b else float(bool(a))

    def vm_peak(s):
        dev = s - np.trace(s, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        return float(np.sqrt(1.5 * np.sum(dev**2, axis=(1, 2))).max())

    u, s, e = current
    m = vm_peak(s)
    if previous is None:
        return dict(surface_peak_mpa=m)
    v, t, f = previous
    return dict(
        surface_peak_mpa=m,
        stress_change=ratio(weighted(s - t), weighted(s)),
        displacement_change=ratio(weighted(u - v), weighted(u)),
        energy_change=abs(1 - f / e),
        peak_change=ratio(abs(m - vm_peak(t)), m),
    )


def terminal(iteration, depth, limit):
    if depth >= limit:
        return "depth_limit"
    if iteration >= 4:
        return "pass_limit"
    return None


def stop(data, iteration, depth, limit):
    if data["indicator"] < 1.0e-8:
        return "equilibrium"
    if (
        iteration
        and data["indicator"] <= 0.10
        and data["displacement_change"] <= 0.005
        and data["energy_change"] <= 0.002
        and data["stress_change"] <= 0.02
        and data["peak_change"] <= 0.05
    ):
        return "stable"
    return terminal(iteration, depth, limit)


SUPPORT_THRESHOLD = 0.001


class BudgetBound(mech.DofBudget):
    """Count of strong free components witnessed on a subset of the rule."""


def budget_bound(cells, frame, masks, lay, q, budget, kernel, pilots, body=None):
    """Lower sum for the discrete support of nonnegative THB splines."""
    trans, sites = mech.transform(frame, masks, lay)
    free = sites[:, 2] >= 0
    if 3 * free.sum() <= budget or any(np.any(op.data < 0) for op, _ in trans):
        return 0
    bounds = np.cumsum([0, *map(len, lay["rows"])])
    mom, n = volume_rule(body, cells, frame, lay, q, bounds, kernel, pilots, subset=True)
    # Error guard for retained floating samples, including contraction of
    # moments with signed monomial coefficients. See physical-grid.md.
    ops = n + sum(op.nnz + ids.size for op, ids in trans) + 128
    guard = 128 * np.finfo(float).eps * ops
    if (
        guard >= 1
        or not np.isfinite(mom).all()
        or not np.prod(frame["h"]) > np.finfo(float).tiny * ops**2
    ):
        return 0
    partial, _ = mech.support(
        frame,
        np.split(mom, bounds[1:-1]),
        [None] * len(trans),
        trans,
        lay["scales"],
        guard=guard,
    )
    if not np.isfinite(partial).all():
        return 0
    count = 3 * int(np.count_nonzero(free & (partial >= SUPPORT_THRESHOLD)))
    print("budget subset samples", n, "free lower bound", count, flush=True)
    return count


def iteration(
    body,
    cells,
    frame,
    job,
    probes,
    masks,
    q,
    budget,
    previous,
    kernel=None,
    pilots=None,
    solver=None,
    screen=False,
    boundary_cache=None,
):
    start = monotonic()
    lay = hi.leaves(masks)
    leaves = len(lay["levels"])
    if leaves > 80000:
        raise LeafBudget(leaves)
    if screen and kernel is not None and q >= 9:
        lower = budget_bound(cells, frame, masks, lay, q, budget, kernel, pilots, body)
        print("budget_screen_s", monotonic() - start, flush=True)
        if lower > budget:
            raise BudgetBound(lower)
    # The body, frame, job and mask lists are immutable for this call.
    # A rejected proposal must not evict the accepted boundary load.
    order = max(q, job["order"])
    reuse = (
        boundary_cache is not None
        and boundary_cache.get("grid") is masks
        and boundary_cache["order"] == order
    )
    M, F, n = mech.integrate(
        body,
        cells,
        frame,
        lay,
        job,
        q,
        kernel=kernel,
        pilots=pilots,
        loads=boundary_cache["loads"] if reuse else None,
    )
    r = mech.compute(
        frame,
        masks,
        lay,
        job,
        M,
        F,
        n,
        q,
        SUPPORT_THRESHOLD,
        start,
        max_dofs=budget,
        solver=solver,
        kernel=kernel,
    )
    if boundary_cache is not None:
        boundary_cache.update(grid=masks, order=order, loads=F)
    eta, (u, s), log = estimate(frame, masks, lay, M, r, probes, job["material"])
    fields = (u, s, r["strain_energy_n_mm"])
    log.update(
        order=q,
        matrix_free=r["matrix_free"],
        free_dofs=r["free_dofs"],
        leaves=leaves,
        depth=len(masks) - 1,
        energy_n_mm=fields[-1],
        samples=n,
        **changes(previous, fields, probes[:, 6]),
    )
    elapsed = monotonic() - start
    print("THB pass_s", elapsed, flush=True)
    if sys.platform.startswith("linux"):
        import resource

        print(
            "solver_peak_rss_kib",
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "helper_peak_rss_kib",
            resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
            flush=True,
        )
    return lay, r, eta, log, fields


class LeafBudget(ValueError):
    pass


def solve(
    body, cells, job, count, q, levels, budget, *, kernel=None, schedule="adaptive"
):
    with mech.Session() as solver:
        return _solve(
            body, cells, job, count, q, levels, budget, kernel, schedule, solver
        )


def _solve(body, cells, job, count, q, levels, budget, kernel, schedule, solver):
    start = monotonic()
    if (
        type(levels) is not int
        or not 1 <= levels <= 6
        or type(budget) is not int
        or budget < 1
    ):
        raise ValueError("invalid automatic THB depth or DOF budget")
    if schedule not in ("adaptive", "check-order", "predict"):
        raise ValueError("invalid automatic THB schedule")
    cells, frame = mech.pg.prepare_grid(body, cells, job, count, q, SUPPORT_THRESHOLD)
    base, curved, probes = initial(
        body, cells, job, frame, levels, predict=schedule == "predict"
    )
    prediction = predicted_seed(base, curved, levels) if schedule == "predict" else None
    masks = prediction if prediction is not None else base
    history = []
    accepted = base
    previous = None
    pilots = volume_pilots(cells, frame) if kernel is not None else None
    pilot = min(q, 6)
    boundary_cache = {}

    def evaluate(grid, order):
        return iteration(
            body,
            cells,
            frame,
            job,
            probes,
            grid,
            order,
            budget,
            previous,
            kernel,
            pilots,
            solver,
            grid is not accepted and previous is not None and schedule != "check-order",
            boundary_cache,
        )

    while True:
        limit = terminal(len(history), len(masks) - 1, levels)
        direct = limit and pilot != q and schedule != "check-order"
        try:
            lay, sol, eta, data, fields = evaluate(masks, q if direct else pilot)
        except (mech.DofBudget, LeafBudget) as error:
            reason = (
                "dof_budget" if isinstance(error, mech.DofBudget) else "leaf_budget"
            )
            if not history:
                if prediction is not None:
                    prediction, masks = None, base
                    continue
                raise ValueError(f"initial THB {reason} exceeded ({error})") from error
            key = "dof_lower_bound" if isinstance(error, BudgetBound) else reason
            history[-1]["rejected_" + key] = int(error.args[0])
            masks = accepted
            break
        accepted = masks
        previous = fields
        if direct:
            # Differences now include both order and space. Never infer stability.
            data["check"] = "terminal_order"
            reason = limit
        else:
            reason = stop(data, len(history), len(masks) - 1, levels)
        history.append(data)
        if reason:
            break
        try:
            proposal, stats = expand(
                masks,
                lay,
                eta,
                curved,
                levels,
                transverse=levels if prediction is not None else 3,
            )
        except LeafBudget:
            reason = "lookup_budget"
            break
        data.update(stats)
        if len(proposal) == len(masks) and all(
            np.array_equal(a, b) for a, b in zip(proposal, masks)
        ):
            reason = "no_new_cells"
            break
        masks = proposal
    if history[-1]["order"] != q:
        _, sol, _, final, _ = evaluate(masks, q)
        history.append(dict(final, check="requested_order"))
        if reason in ("stable", "equilibrium") and stop(
            final, 1, len(masks) - 1, levels
        ) not in ("stable", "equilibrium"):
            reason = "order_sensitive"
    sol.update(
        sampled_cells=cells,
        thb_requested_levels=levels,
        thb_leaf_count=history[-1]["leaves"],
        thb_solver=os.environ.get("SCT_THB_DIRECT", "scipy"),
        thb_adaptivity=dict(
            seed="sweep" if curved else "spatial",
            schedule=schedule,
            reuse=solver.reuse,
            integration="product" if product_rule() else "gauss",
            stencil=os.environ.get("SCT_THB_STENCIL", "numpy"),
            predicted=prediction is not None,
            budget=budget,
            stop=reason,
            history=history,
        ),
        seconds=monotonic() - start,
    )
    return sol
