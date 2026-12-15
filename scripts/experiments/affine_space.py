"""Numerical rational field on unmodified single-span native cells."""

from itertools import product, permutations
from functools import lru_cache
import numpy as np
from scipy.interpolate import BSpline
from scipy import sparse
from native_analysis.traction_jump import face_pairs
from trace_kernel import kernel
from trace_lift import stiffness


def grid(*axes):
    return np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, len(axes))


def prepare(p, c, minimum=2):
    degree = np.maximum(minimum, p["degrees"])
    if np.any((degree < 1) | (degree > 4)):
        raise ValueError("trial requires linear to quartic axes")
    a, b = np.array(c["domain"]).T
    h = np.array(p["controls"], float).reshape(*p["shape"], 4)
    factors = []
    for d, g, k, n, l, r in zip(degree, p["degrees"], p["knots"], p["shape"], a, b):
        knots = np.array([i / j for i, j in k])
        if np.any((knots > l) & (knots < r)) or l >= r:
            raise ValueError("expected one nonempty span restriction")
        factors.append(
            BSpline(knots, np.eye(n), g, extrapolate=False)(np.linspace(l, r, d + 1))
        )
    v = np.einsum("ia,jb,kc,abcm->ijkm", *factors, h, optimize=True).reshape(-1, 4)
    if not np.all(np.isfinite(v)) or v[:, 3].min() <= 0:
        raise ValueError("invalid homogeneous sampling")
    c.update(
        field_degrees=degree.tolist(),
        field_weights=v[:, 3].tolist(),
        field_xyz=(v[:, :3] / v[:, 3:]).tolist(),
    )
    for k in ("rail_coefficients", "u_mm", "scalar_dofs", "products"):
        c.pop(k, None)


def basis(c, x, *, positions_only=False):
    from numpy.polynomial.polynomial import polyvander

    val = []
    diff = []
    for d, r in zip(c["field_degrees"], x.T):
        t = np.linspace(0, 1, d + 1)
        coeff = np.linalg.inv(polyvander(t, d))
        val.append(polyvander(r, d) @ coeff)
        if not positions_only:
            diff.append(polyvander(r, d - 1) @ (np.arange(1, d + 1)[:, None] * coeff[1:]))

    def tensor(v):
        return np.einsum("ni,nj,nk->nijk", *v).reshape(len(x), -1)

    w = np.array(c["field_weights"])
    v = tensor(val) * w
    den = v.sum(1, keepdims=True)
    if np.any(den <= 0):
        raise ValueError("invalid denominator")
    v /= den
    if positions_only:
        return v @ np.asarray(c["field_xyz"])
    dv = np.stack([tensor(val[:k] + [diff[k]] + val[k + 1 :]) * w for k in range(3)], 2)
    dv = (dv - v[:, :, None] * dv.sum(1, keepdims=True)) / den[:, :, None]
    net = np.asarray(c["field_xyz"])
    j = (net - net[0]).T @ dv
    if "products" in c:
        from physical_products import extend

        v, dv = extend(c, v, dv, j, net)
    return v, dv, j


def evaluate_field(c, x, mat, *, stresses, trace=False):
    v, d, j = basis(c, x)
    xyz = v[:, : len(c["field_xyz"])] @ c["field_xyz"]
    u = np.array(c["u_mm"])
    if not stresses:
        return xyz, v @ u
    centered = u.copy()
    centered[: len(c["field_xyz"])] -= u[0]
    g = centered.T @ d @ np.linalg.inv(j)
    eps = (g + g.transpose(0, 2, 1)) / 2
    nu = mat["poisson"]
    stress = (
        mat["young_mpa"]
        / (1 + nu)
        * (
            eps
            + np.trace(eps, axis1=1, axis2=2)[:, None, None]
            * np.eye(3)
            * nu
            / (1 - 2 * nu)
        )
    )
    if trace:
        return xyz, v @ u, stress, j
    dev = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
    return eps, stress, np.sqrt(1.5 * (dev**2).sum((1, 2)))


def face_ids(c, k, s):
    return np.take(
        np.array(c["scalar_dofs"]).reshape(np.array(c["field_degrees"]) + 1),
        -1 if s else 0,
        k,
    )


def orient(x, o):
    flip = [o.get("flip_first", False), o.get("flip_second", False)]
    z = np.where(flip, 1 - x, x)
    return z[:, ::-1] if o.get("swap") else z


def traces(cells, pair, n, jet=False):
    a, b, o, _ = pair
    uv = grid(*[np.linspace(0.025, 0.975, n)] * 2)
    result = []
    for (i, k, s), t in [(a, uv), (b, orient(uv, o))]:
        c = cells[i]
        v, d, j = basis(c, np.insert(t, k, s, axis=1))
        xyz = v[:, : len(c["field_xyz"])] @ c["field_xyz"]
        if not result:
            ref = xyz
            direction = j[:, :, k, None]
        elif not np.allclose(xyz, ref, rtol=0, atol=1e-11 * np.max(abs(ref))):
            raise ValueError("different traces")
        if jet:
            v = (d @ np.linalg.solve(j, direction))[:, :, 0]
        result.append(v)
    return np.concatenate([result[0], -result[1]], axis=1)


def numbering(cells, pairs):
    from scipy.sparse.csgraph import connected_components

    start = 0
    for c in cells:
        end = start + len(c["field_weights"])
        c["scalar_dofs"] = np.arange(start, end)
        start = end
    edges = []
    mixed = []
    for pair in pairs:
        a, b, o, _ = pair

        def info(f):
            i, k, s = f
            c = cells[i]
            return face_ids(c, k, s)

        left, right = info(a), info(b)
        if o.get("swap"):
            right = right.T
        for axis, key in enumerate(["flip_first", "flip_second"]):
            if o.get(key):
                right = np.flip(right, axis)
        if left.shape != right.shape:
            mixed.append(pair)
            continue

        def w(f, idx):
            c = cells[f[0]]
            return np.array(c["field_weights"])[idx - c["scalar_dofs"][0]]

        ratio = w(a, left) / w(b, right)
        if np.max(abs(ratio / ratio.flat[0] - 1)) > 1e-11:
            mixed.append(pair)
            continue
        edges.extend(zip(left.ravel(), right.ravel()))
    r, t = zip(*edges) if edges else ([], [])
    n, ids = connected_components(
        sparse.coo_matrix((np.ones(len(r)), (r, t)), shape=(start, start)),
        directed=False,
    )
    coords = np.zeros((n, 3))
    for c in cells:
        c["scalar_dofs"] = ids[c["scalar_dofs"]].tolist()
        coords[c["scalar_dofs"]] = c["field_xyz"]
    extent = np.ptp(coords, axis=0).max()
    for c in cells:
        if np.max(abs(coords[c["scalar_dofs"]] - c["field_xyz"])) > 1e-11 * extent:
            raise ValueError("inconsistent shared geometry")
    return coords, mixed


def matched_columns(cells, pair, width):
    """Numerical screen for one transverse control line per shared face node."""
    a, b, o, _ = pair
    if width > 1 + sum(cells[i]["field_degrees"][k] for i, k, _ in (a, b)):
        return False
    left, right = [face_ids(cells[i], k, s) for i, k, s in (a, b)]
    if o.get("swap"):
        right = right.T
    for axis, key in enumerate(("flip_first", "flip_second")):
        if o.get(key):
            right = np.flip(right, axis)
    if not np.array_equal(left, right):
        return False
    order = 1 + sum(max(cells[i]["field_degrees"]) for i, _, _ in (a, b))
    uv = rule(max(9, order), 2)[0]
    x, y = [
        (2 * s - 1) * basis(cells[i], np.insert(t, k, s, axis=1))[2][:, :, k]
        for (i, k, s), t in ((a, uv), (b, orient(uv, o)))
    ]
    if not np.any(y):
        return False
    ratio = -np.vdot(x, y) / np.vdot(y, y)
    size = np.linalg.norm(x, axis=1)
    return bool(
        ratio > 0
        and np.all(size > 0)
        and np.all(np.linalg.norm(x + ratio * y, axis=1) <= 1e-10 * size)
    )


def equations(cells, pairs, n, jet=False, matched=False):
    rows = []
    cols = []
    vals = []
    selected = []
    count = 0
    for pair in pairs:
        a, b = pair[:2]
        ids, inv = np.unique(
            cells[a[0]]["scalar_dofs"] + cells[b[0]]["scalar_dofs"], return_inverse=True
        )
        raw = traces(
            cells,
            pair,
            max(8, 1 + sum(max(cells[f[0]]["field_degrees"]) for f in (a, b))),
            jet,
        )
        m = np.zeros((len(raw), len(ids)))
        np.add.at(m.T, inv, raw.T)
        _, s, v = np.linalg.svd(m, full_matrices=False)
        rank = int((s > s[0] * 1e-10).sum())
        if jet and rank > min(face_ids(cells[i], k, t).size for i, k, t in (a, b)):
            continue

        from scipy.linalg import qr

        m = v[:rank]
        _, _, perm = qr(m, pivoting=True, mode="economic")
        v = np.linalg.solve(m[:, perm[:rank]], m)
        if jet:
            width = np.max((abs(v) > 1e-11).sum(1))
            if width > 6 and not (matched and matched_columns(cells, pair, width)):
                continue
        selected.append(list(a + b))
        i, j = np.where(abs(v) > 1e-11)
        rows.extend(i + count)
        cols.extend(ids[j])
        vals.extend(v[i, j])
        count += rank
    return sparse.csr_matrix((vals, (rows, cols)), shape=(count, n)), selected


def compatibility(cells, n):
    from scipy.linalg import qr

    rr = []
    cc = []
    vv = []
    count = 0
    for c in cells:
        for rail in c["rails"]:
            x = np.zeros((17, 3))
            k = 3 - sum(a for a, _ in rail)
            x[:, k] = np.linspace(0.01, 0.99, len(x))
            for axis, side in rail:
                x[:, axis] = side
            _, d, j = basis(c, x)
            _, s, v = np.linalg.svd(j)
            if np.any(s[:, 2] > s[:, 0] * 1e-8):
                raise ValueError("not a simple rail")
            m = (d @ v[:, -1, :, None])[:, :, 0]
            # Restrict to the two transverse derivative stencils and
            # remove roundoff on physical affine modes before rank detection.
            active = np.where(abs(m).max(0) > 1e-12)[0]
            m = m[:, active]
            xyz = np.array(c["field_xyz"])[active]
            modes = np.column_stack(
                [np.ones(len(active)), (xyz - xyz.mean(0)) / np.ptp(xyz, axis=0).max()]
            )
            if abs(m @ modes).max() > 1e-9:
                raise ValueError("rail violates affine modes")
            m -= m @ modes @ np.linalg.pinv(modes, rcond=1e-11)
            _, h, w = np.linalg.svd(m, full_matrices=False)
            rank = int((h > 1e-9 * h[0]).sum())
            t = w[:rank]
            t = t - (t @ modes) @ np.linalg.pinv(modes, rcond=1e-11)
            _, _, perm = qr(t, pivoting=True, mode="economic")
            t = np.linalg.solve(t[:, perm[:rank]], t)
            i, l = np.where(abs(t) > 1e-10)
            rr.extend(i + count)
            cc.extend(np.array(c["scalar_dofs"])[active[l]])
            vv.extend(t[i, l])
            count += rank
    return sparse.csr_matrix((vv, (rr, cc)), shape=(count, n))


def affine_pivots(p, xyz):
    modes = np.column_stack(
        [np.ones(len(xyz)), (xyz - xyz.mean(0)) / np.ptp(xyz, axis=0).max()]
    )
    rows = np.flatnonzero((p.getnnz(axis=1) == 1) & (p.sum(axis=1).A.ravel() == 1))
    pivot = np.full(p.shape[1], -1)
    pivot[p[rows].indices] = rows
    if np.any(pivot < 0):
        raise ValueError("missing free row")
    return modes, pivot


def reduce_space(body, cells, smooth, rails=False, screen=False, matched=False):
    pairs = list(face_pairs(body, cells))
    xyz, mixed = numbering(cells, pairs)
    n = len(xyz)
    a, _ = equations(cells, mixed, n)
    selected = []
    if smooth:
        jets, selected = equations(cells, pairs, n, True, matched)
        a = sparse.vstack([a, jets]).tocsr()

    print("nodes, mixed, jets, rows", n, len(mixed), len(selected), a.shape, flush=True)
    p = kernel(a, 1e-9, spectral=False)
    if rails:
        b = compatibility(cells, n)
        p = p @ kernel(b @ p, 1e-9)
        a = sparse.vstack([a, b]).tocsr()
    if screen:
        from affine_balance import jump, filtered

        b = jump(body, cells, n, 8, True)
        print("stiff directions", b.shape, flush=True)
        if b.shape[0]:
            modes, pivot = affine_pivots(p, xyz)
            p = p @ filtered(b @ p, modes[pivot])
            a = sparse.vstack([a, b]).tocsr()
    modes, pivot = affine_pivots(p, xyz)
    defect = abs(p @ modes[pivot] - modes).max()
    residual = abs(a @ p).max() if a.shape[0] else 0.0
    print(
        "projection",
        p.shape,
        p.nnz,
        "affine",
        defect,
        "constraint",
        residual,
        flush=True,
    )
    if not defect < 1e-8 or not residual < 1e-7:
        raise ValueError("unstable reduction")
    return (
        p,
        selected,
        dict(affine=float(defect), constraint=float(residual), mixed=len(mixed)),
    )


@lru_cache(None)
def rule(q, dim):
    x, w = np.polynomial.legendre.leggauss(q)
    return grid(*[(x + 1) / 2] * dim), np.prod(grid(*[w / 2] * dim), axis=1)


def integration(c, q):
    x, w = rule(q, 3)
    r, s, t = x.T
    if c.get("singular_vertex"):
        raise ValueError("unsupported vertex")
    corners = c.get("singular_corners")
    if corners:
        for side in product([0, 1], repeat=3):
            if list(side) not in corners:
                yield np.where(side, 1 - x / 2, x / 2), w / 8
            else:
                for axes in permutations(range(3)):
                    v = np.column_stack([r, r * s, r * s * t])[:, axes]
                    yield np.where(side, 1 - v / 2, v / 2), w * r * r * s / 8
    elif len(c["rails"]) == 1:
        (k, a), (l, b) = c["rails"][0]
        for u, v in [(r, r * s), (r * s, r)]:
            p = np.empty_like(x)
            p[:, k] = 1 - u if a else u
            p[:, l] = 1 - v if b else v
            p[:, 3 - k - l] = t
            yield p, w * r
    elif not c["rails"]:
        yield x, w
    else:
        raise ValueError("unsupported rail pattern")


def boundary(body, cells, tag):
    for record in body["boundary_regions"]:
        if record["feature"] != tag:
            continue
        region = record["region"]
        k, t = region["axis"], int(region["upper"])
        lo, hi = np.array([[a / b for a, b in axis] for axis in region["domain"]]).T
        total = 0.0
        parent = next(p for p in body["parents"] if p["id"] == region["parent"])
        a, b = parent["knots"][k][-1 if t else 0]
        for c in cells:
            if c["native_parent_id"] != region["parent"] or c["domain"][k][t] != a / b:
                continue
            lower, upper = np.delete(c["domain"], k, 0).T
            if np.any((lower >= hi) | (upper <= lo)):
                continue
            if np.any((lower < lo) | (upper > hi)):
                raise ValueError("partial face")
            total += np.prod(upper - lower)
            yield c, k, t
        if not np.isclose(total, np.prod(hi - lo), rtol=1e-10, atol=0):
            raise ValueError("boundary coverage")


def conditions(body, cells, job, p):
    (support,) = job["supports"]
    (load,) = job["loads"]
    if support["components"] != [0, 1, 2] or any(
        set(x["select"]) != {"feature"} for x in [support, load]
    ):
        raise ValueError("expected full clamp and traction")
    fixed = np.unique(
        np.concatenate(
            [
                face_ids(c, k, t).ravel()
                for c, k, t in boundary(body, cells, support["select"]["feature"])
            ]
        )
    )
    reduction = kernel(p[fixed], 1e-10, spectral=False)
    p = p @ reduction
    if abs(p[fixed]).max() > 1e-9:
        raise ValueError("support leakage")
    return conditions_load(body, cells, job, p)


def conditions_load(body, cells, job, p):
    (load,) = job["loads"]
    f = np.zeros((p.shape[0], 3))
    uv, w = rule(job["order"], 2)
    for c, k, t in boundary(body, cells, load["select"]["feature"]):
        v, _, j = basis(c, np.insert(uv, k, t, axis=1))
        area = np.linalg.norm(
            np.cross(j[:, :, (k + 1) % 3], j[:, :, (k + 2) % 3]), axis=1
        )
        f[c["scalar_dofs"]] += np.outer((w * area) @ v, load["vector_mpa"])
    if not np.linalg.norm(f) > 0:
        raise ValueError("empty load")
    return p, f.ravel()


def assemble(cells, n, mat, q):
    rows = []
    cols = []
    vals = []
    for c in cells:
        ids = (3 * np.array(c["scalar_dofs"])[:, None] + np.arange(3)).ravel()
        m = 0.0
        for x, w in integration(c, q):
            _, d, j = basis(c, x)
            det = np.linalg.det(j)
            if not np.all(det > 0):
                raise ValueError("invalid Jacobian")
            m += stiffness(d @ np.linalg.inv(j), w * det, mat)
        rows.append(np.repeat(ids, len(ids)))
        cols.append(np.tile(ids, len(ids)))
        vals.append(m.ravel())
    return sparse.coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(3 * n, 3 * n),
    ).tocsr()


def solve(
    folder,
    q,
    smooth,
    rails=False,
    gamma=0,
    minimum=2,
    screen=False,
    center=False,
    mixed=False,
    enrich=False,
    product=False,
    protect=False,
    schur=False,
    matched=False,
):
    import json
    from trace_solve import project_operator

    def read(key):
        return json.loads((folder / (key + ".json")).read_bytes())

    if matched and not smooth:
        raise ValueError("Matched jets require smoothing")
    if schur and not (
        protect and product and mixed and gamma > 0 and not screen and not center
    ):
        raise ValueError("Schur requires mixed protected products and positive balance")
    body = read("feature")["body"]
    job = read("job")
    cells = read("auto")["sampled_cells"]
    parents = {p["id"]: p for p in body["parents"]}
    for c in cells:
        prepare(parents[c["native_parent_id"]], c, minimum)
    if enrich:
        from affine_mixed import enrich_transverse

        enriched_axes = enrich_transverse(cells, parents)
    p, joins, diag = reduce_space(body, cells, smooth, rails, screen, matched)
    if enrich:
        diag["enriched_axes"] = enriched_axes
    p, f = conditions(body, cells, job, p)
    base = p.shape[0]
    if product:
        from physical_products import choose, attach

        keys, omitted = choose(cells, p, True) if protect else (choose(cells, p), None)
        diag["product_modes"] = len(keys) + (6 if protect else 0)
        local_count = p.shape[1] + len(keys)
        p = attach(cells, p, keys, omitted)
        _, f = conditions_load(body, cells, job, p)
    print("free", p.shape[1] * 3, "nnz", p.nnz, flush=True)
    k = assemble(cells, p.shape[0], job["material"], q)
    if gamma:
        from affine_balance import balance

        factors = [] if mixed else None
        kp, fp = balance(body, cells, job, k, f, gamma, q, center, factors)
        if schur and not factors:
            raise ValueError("no mixed factors")
        if factors:
            from affine_mixed import project_mixed

            res, u = project_mixed(
                kp,
                fp,
                p,
                factors,
                gamma * job["material"]["young_mpa"],
                base,
                3 * (p.shape[1] - local_count) if schur else 0,
            )
        else:
            res, u = project_operator(kp, fp, p, base)
        res.update(
            penalized_energy_n_mm=res["internal_energy_n_mm"],
            physical_work_half_n_mm=float(u @ f / 2),
            gamma=gamma,
        )
        res["strain_energy_n_mm"] = res["internal_energy_n_mm"] = float(u @ (k @ u) / 2)
        print("physical", res, flush=True)
    else:
        res, u = project_operator(k, f, p, base)
    for c in cells:
        c["u_mm"] = u.astype(float).reshape(-1, 3)[c["scalar_dofs"]].tolist()
    name = ("rail-" if rails else "") + ("smooth" if smooth else "rational") + str(q)
    if gamma:
        name = f"balanced{gamma}-" + name
    if minimum == 1:
        name = "native-" + name
    if screen:
        name = "screen-" + name
    if center:
        name = "center-" + name
    if mixed:
        name = "mixed-" + name
    if enrich:
        name = "enrich-" + name
    if product:
        name = "product-" + name
    if protect:
        name = "protected-" + name
    if schur:
        name = "schur-" + name
    if matched:
        name = "matched-" + name
        diag["matched"] = True
    res.update(
        load_order=job["order"],
        sampled_cells=cells,
        field_basis="experimental_affine_rational",
        order=q,
        joins=joins,
        diagnostic=diag,
    )
    (folder / (name + ".json")).write_text(json.dumps(res, allow_nan=False))


if __name__ == "__main__":
    from pathlib import Path
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("order", type=int)
    for flag in [
        "smooth",
        "native",
        "rails",
        "screen",
        "center",
        "mixed",
        "enrich",
        "product",
        "protect",
        "schur",
        "matched",
    ]:
        parser.add_argument("--" + flag, action="store_true")
    parser.add_argument("--balance", type=float, default=0.0)
    args = parser.parse_args()
    if args.schur and not (args.protect and args.mixed):
        parser.error("--schur requires --mixed and --protect")
    if (
        args.order < 1
        or args.balance < 0
        or not np.isfinite(args.balance)
        or (args.mixed and (args.center or args.screen or not args.balance))
        or (args.center and not args.balance)
    ):
        parser.error(
            "use positive order, nonnegative balance and positive balance for --center or --mixed. --mixed excludes --screen and --center"
        )
    solve(
        args.folder,
        args.order,
        args.smooth,
        args.rails,
        args.balance,
        1 if args.native else 2,
        args.screen,
        args.center,
        args.mixed,
        args.enrich,
        args.product or args.protect,
        args.protect,
        args.schur,
        args.matched,
    )
