"""Physical Q2 THB mechanics on directional or fully spatial hierarchies."""

from time import monotonic
import os
import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree
import physical_grid as pg
import physical_hierarchy as hierarchy
from sparse_spd import Session, corrected
import physical_action
import physical_multigrid as mg
from physical_thb_space import (
    sweep_markers,
    regions,
    leaves,
    transform as transverse_transform,
)
from physical_thb_integration import integrate, locate_leaf


def transform(frame, masks, lay):
    if "scales" in lay:
        return hierarchy.transform(frame, masks, lay)
    return transverse_transform(frame, masks, lay)


def support(frame, ms, f, transforms, scales=None, *, guard=None):
    count = transforms[0][0].shape[1]
    loads = np.zeros(count)
    mass = np.zeros(count)
    total = np.zeros(count)
    c = np.array([[0.5, 0.5, 0], [-1.0, 1.0, 0], [0.5, -1.0, 0.5]])
    B = np.kron(np.kron(c, c), c)
    w = np.array([1.0, 4.0, 1.0]) / 6
    full = np.kron(np.kron(w, w), w)
    for depth, ((op, ids), m, a) in enumerate(zip(transforms, ms, f)):

        def accumulate(values):
            return op.T @ np.bincount(
                ids.ravel(), values.ravel(), minlength=op.shape[0]
            )

        local = m.reshape(-1, 5, 5, 5)[:, :3, :3, :3].reshape(-1, 27) @ B
        if guard is None:
            loads += accumulate(a)
        else:
            local = np.maximum(0, local - guard * (m[:, :1] + np.finfo(float).tiny))
        mass += accumulate(local)
        total += (
            accumulate(np.broadcast_to(full, ids.shape))
            * np.prod(frame["h"])
            / (4**depth if scales is None else np.prod(scales[depth]))
        )
    if not np.all(total > 0):
        raise ValueError("empty THB support")
    ratio = mass / total
    if guard is not None:
        ratio *= 1 - guard
    return ratio, loads


def constraints(sites, ratio, loaded, threshold):
    """Keep well-supported splines. Continue weak coefficients from the material."""
    active = (ratio > 1.0e-15) | (loaded > 0)
    good = ratio >= threshold
    plane = sites[:, 2] < 0
    pairs = np.flatnonzero(plane)
    if np.any(pairs + 1 >= len(sites)) or not np.array_equal(
        sites[pairs] * [1, 1, -1], sites[pairs + 1]
    ):
        raise ValueError("unpaired clamp trace")
    active[pairs + 1] |= active[pairs]
    free = np.flatnonzero(good & ~plane)
    weak = np.flatnonzero(active & ~good & ~plane)
    if len(free) < 4:
        raise ValueError("insufficient resolved material")
    # Weighted affine reproduction at Greville points, also at mixed levels.
    tree = cKDTree(sites[free])
    k = min(24, len(free))
    dist, cols = tree.query(sites[weak], k=k)
    if np.any(dist[:, 0] > 4):
        raise ValueError("weak support far from resolved material")
    diff = sites[free[cols]] - sites[weak, None]
    V = np.concatenate([np.ones((*cols.shape, 1)), diff], axis=-1)
    w = 1 / dist**4
    a = V.transpose(0, 2, 1) * w[:, None]
    rows = np.linalg.pinv(a @ V, hermitian=True)[:, 0:1, :] @ a
    if not np.allclose(rows @ V, [1, 0, 0, 0], atol=1.0e-10, rtol=0):
        raise ValueError("weak stencil loses affine reproduction")
    red = sparse.csr_matrix(
        (
            np.r_[np.ones(len(free)), rows.ravel()],
            (
                np.r_[free, np.repeat(weak, k)],
                np.r_[np.arange(len(free)), cols.ravel()],
            ),
        ),
        shape=(len(sites), len(free)),
    )
    return sparse.diags(np.where(plane, -1.0, 1.0)) @ red[np.arange(len(sites)) + plane]


def factor(A, b):
    with Session() as solver:
        return solver.solve(A, b)


def local_frame(frame, depth, scales=None):
    scale = np.array([1, 2**depth, 2**depth]) if scales is None else scales[depth]
    return dict(frame, n=frame["n"] * scale, h=frame["h"] / scale)


class DofBudget(ValueError):
    pass


def vector_blocks(op):
    """Lift scalar THB extraction or support constraints without scalar COO."""
    return sparse.bsr_matrix(
        (op.data[:, None, None] * np.eye(3), op.indices, op.indptr),
        shape=tuple(3 * n for n in op.shape),
    )


def assembled(frame, trans, M, scales, sites, material, P, start, kernel):
    K = sparse.bsr_matrix((len(sites) * 3,) * 2, blocksize=(3, 3))
    for depth, ((op, idx), m) in enumerate(zip(trans, M)):
        if not len(m) or not np.any(m[:, 0] > 0):
            continue
        block = pg.assemble(
            local_frame(frame, depth, scales), material, m, idx, stencil=True, kernel=kernel
        )
        B = vector_blocks(op.tocsr())
        K += B.T @ (block.tobsr(blocksize=(3, 3)) @ B)
        del block, B
    # Symmetrize in displacement blocks. A single vanishing cross term
    # inside a coupled pair must not change its symbolic graph.
    A = P.T @ K @ P
    A = ((A + A.T) * 0.5).tocsr()
    print("assembled", A.shape[0], A.nnz, monotonic() - start, flush=True)
    return K, A


def compute(
    frame,
    masks,
    lay,
    job,
    M,
    F,
    samples,
    q,
    threshold,
    start,
    *,
    fixed_extension=None,
    max_dofs=None,
    solver=None,
    kernel=None,
):
    assembly = monotonic()
    mode = solver.reuse if solver is not None else "off"
    two_level = mode == "two-level" and len(masks) > 1
    if mode in ("matrix-free", "two-level") and kernel is None:
        raise ValueError("matrix-free THB requires the Rust helper")
    raw = [] if two_level else None
    trans, sites = (hierarchy.transform(frame, masks, lay, raw) if two_level
                    else transform(frame, masks, lay))
    scales = lay.get("scales")
    ratio, loads = support(frame, M, F, trans, scales)
    # A quadrature study can reuse precisely the same reduced spline space.
    ext = (
        constraints(sites, ratio, loads, threshold)
        if fixed_extension is None
        else fixed_extension
    )
    if max_dofs is not None and 3 * ext.shape[1] > max_dofs:
        raise DofBudget(3 * ext.shape[1])
    if solver is not None:
        solver.preparing(masks)
    P = vector_blocks(ext.tocsr())
    force = np.outer(loads, np.array(job["loads"][0]["vector_mpa"]) @ frame["axes"])
    rhs = P.T @ force.ravel()
    if not np.linalg.norm(rhs) > 0:
        raise ValueError("no applied load on free THB coefficients")
    print("leaf counts", [len(x) for x in M], "dofs", len(rhs), flush=True)
    matrix_free = solver is not None and solver.can_apply(masks, ext)
    stencil = os.environ.get("SCT_THB_STENCIL", "numpy")
    if stencil not in ("numpy", "rust") or (stencil == "rust" and kernel is None):
        raise ValueError("SCT_THB_STENCIL requires numpy or an available rust kernel")
    if matrix_free:
        widths = [local_frame(frame, d, scales)["h"] for d in range(len(M))]
        with physical_action.worker(kernel, trans, M, widths, job["material"]) as apply:
            A = physical_action.reduced(apply, P)
            factor_start = monotonic()
            u = corrected(A, rhs, solver.solver, solver.first, 160 if two_level else 20)
            U = P @ u
            internal = apply(U)
            print("matrix-free final action", flush=True)
    else:
        K, A = assembled(frame, trans, M, scales, sites, job["material"], P, start, kernel if stencil == "rust" else None)
        factor_start = monotonic()
        if two_level:
            solver.close()
            T, free = mg.transfer(frame, sites, trans, raw, M, F, scales, threshold,
                                  ratio, ext, support, constraints)
            solver.solver = mg.TwoLevel(A, vector_blocks(T), sites[free], ratio[free], solver.mode)
            solver.space, solver.ext = masks, ext.tocsr(copy=True)
            solver.ext.sum_duplicates()
            u = corrected(A, rhs, solver.solver, None, 160)
            solver.first = u.copy()
        else:
            u = factor(A, rhs) if solver is None else solver.solve(A, rhs, masks, ext)
        U = P @ u
        internal = K @ U
    print(
        "THB assembly_s",
        factor_start - assembly,
        "linear_s",
        monotonic() - factor_start,
        flush=True,
    )
    res, rel = equilibrium(P, force, rhs, U, internal, start)
    return dict(
        frame={k: v.tolist() for k, v in frame.items()},
        coefficients=U.reshape(-1, 3).tolist(),
        **hierarchy_marks(masks, scales),
        free_dofs=len(u),
        matrix_free=matrix_free,
        field_basis="physical_q2_c1",
        order=q,
        load_order=max(q, job["order"]),
        samples=int(samples),
        relative_residual=float(rel),
        strain_energy_n_mm=float(U @ internal / 2),
        applied_force_n=(force.sum(0) @ frame["axes"].T).tolist(),
        reaction_force_n=(res.reshape(-1, 3).sum(0) @ frame["axes"].T).tolist(),
        volume_mm3=float(sum(m[:, 0].sum() for m in M)),
        area_mm2=float(loads.sum()),
        threshold=threshold,
        seconds=monotonic() - start,
    )


def equilibrium(P, force, rhs, U, internal, start):
    res = internal - force.ravel()
    rel = np.linalg.norm(P.T @ res) / np.linalg.norm(rhs)
    imbalance = np.linalg.norm(
        res.reshape(-1, 3).sum(0) + force.sum(0)
    ) / np.linalg.norm(force.sum(0))
    if not (rel < 1e-8 and imbalance < 1e-8):
        raise ValueError(f"THB equilibrium {rel} {imbalance}")
    print(
        "energy",
        U @ internal / 2,
        "residual",
        rel,
        "balance",
        imbalance,
        "time",
        monotonic() - start,
        flush=True,
    )
    return res, rel


def hierarchy_marks(masks, scales):
    if scales is None:
        marks = dict(thb=[np.flatnonzero(a[::2, ::2]).tolist() for a in masks[1:]])
    else:
        factors = hierarchy.pattern(masks)
        marks = dict(
            thb_splits=factors.tolist(),
            thb=[
                np.flatnonzero(hierarchy.parents(a, k)).tolist()
                for a, k in zip(masks[1:], factors)
            ],
        )
    return marks


def layout(model):
    frame = {k: np.asarray(v) for k, v in model["frame"].items()}
    if "thb_splits" in model:
        masks = hierarchy.unpack(frame["n"], model)
        lay = hierarchy.leaves(masks)
    else:
        masks = [np.ones(frame["n"][1:], dtype=bool)]
        for ids in model["thb"]:
            a = np.zeros_like(masks[-1])
            a.flat[ids] = True
            if np.any(a & ~masks[-1]):
                raise ValueError("non-nested THB regions")
            masks.append(a.repeat(2, 0).repeat(2, 1))
        lay = leaves(frame, masks)
    return frame, masks, lay


def evaluator(model):
    frame, masks, lay = layout(model)
    trans, sites = transform(frame, masks, lay)
    coef = np.asarray(model["coefficients"])
    if coef.shape != (len(sites), 3):
        raise ValueError("THB coefficient count")
    arrays = [(a @ coef, idx) for a, idx in trans]

    def evaluate(x, mat):
        level, row, t = locate_leaf(frame, lay, x)
        v, d = pg.shapes(t, frame["h"])
        if "scales" in lay:
            d *= lay["scales"][level, None, :]
        else:
            d[:, :, 1:] *= (2.0**level)[:, None, None]
        U = np.empty((len(x), 27, 3))
        for depth, (val, idx) in enumerate(arrays):
            sel = level == depth
            U[sel] = val[idx[row[sel]]]
        return pg.elastic_field(frame["axes"], v, d, U, mat)

    return evaluate


def solve(body, cells, job, count, q, levels, *, kernel=None, diagnostics=None):
    start = monotonic()
    if type(levels) is not int or not 1 <= levels <= 6:
        raise ValueError("THB needs one to six transverse refinement levels")
    threshold = 0.001
    cells, frame = pg.prepare_grid(body, cells, job, count, q, threshold)
    marks = sweep_markers(body, cells, job, frame)
    masks = regions(frame, marks, levels)
    if len(masks) == 1:
        raise ValueError("no transverse THB cells marked")
    if np.count_nonzero(masks[-1]) * frame["n"][0] > 80000:
        raise ValueError("THB leaf budget exceeded")
    lay = leaves(frame, masks)
    if sum(map(len, lay["rows"])) > 80000:
        raise ValueError("THB leaf budget exceeded")
    M, F, n = integrate(body, cells, frame, lay, job, q, kernel=kernel)
    result = compute(frame, masks, lay, job, M, F, n, q, threshold, start)
    if diagnostics is not None:
        probes = diagnostics.skin(body, cells, job, frame)
        diagnostics.estimate(frame, masks, lay, M, result, probes, job["material"])
        result["seconds"] = monotonic() - start
    result.update(
        sampled_cells=cells,
        thb_requested_levels=levels,
        thb_leaf_count=sum(map(len, lay["rows"])),
        thb_solver=os.environ.get("SCT_THB_DIRECT", "scipy"),
    )
    return result
