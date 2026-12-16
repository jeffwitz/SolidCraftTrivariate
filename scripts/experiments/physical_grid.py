"""Fitted-domain integration of an unfitted physical spline space."""

from itertools import product
from pathlib import Path
import subprocess
import hashlib
import json
import numpy as np
from scipy import sparse
from sparse_spd import Session
import physical_action
from scipy.spatial import cKDTree
from affine_space import prepare, basis, boundary, grid
from native_analysis.traction_jump import face_pairs
from trace_lift import stiffness


class OutsideProfile(ValueError):
    """Geometry outside the planar-clamp profile, before assembly."""


OFF = np.array(list(product(range(3), repeat=3)))


def indices(ijk, n):
    return np.ravel_multi_index((ijk[:, None, :] + OFF).transpose(2, 0, 1), n + 2)


def shapes(t, h):
    """Cardinal Q2 on the local unit cell. Coefficients at Greville indices."""
    v = np.stack([0.5 * (1 - t) ** 2, 0.5 + t - t * t, 0.5 * t * t], 2)
    d = np.stack([t - 1, 1 - 2 * t, t], 2) / h[None, :, None]

    def tensor(x, y, z):
        return np.einsum("ni,nj,nk->nijk", x, y, z).reshape(len(t), 27)

    a, b, c = v.transpose(1, 0, 2)
    return tensor(a, b, c), np.stack(
        [tensor(d[:, 0], b, c), tensor(a, d[:, 1], c), tensor(a, b, d[:, 2])], 2
    )


GRID_MARGIN = 1e-9


def locate(frame, xyz):
    n = np.asarray(frame["n"])
    z = ((xyz - frame["origin"]) @ frame["axes"]) / frame["h"]
    if (
        not np.all(np.isfinite(z))
        or np.any(z < -GRID_MARGIN)
        or np.any(z > n + GRID_MARGIN)
    ):
        raise ValueError("outside background grid")
    ijk = np.clip(np.floor(z).astype(int), 0, n - 1)
    return ijk, z - ijk


def make_frame(parents, faces, count):
    # Derive a material frame on the supporting plane, independent of world axes.
    c, k, t = faces[0]
    _, _, j = basis(c, np.insert([[0.5, 0.5]], k, t, axis=1))
    u, v = j[0, :, (k + 1) % 3], j[0, :, (k + 2) % 3]
    normal = (1 - 2 * t) * np.cross(u, v)
    normal /= np.linalg.norm(normal)
    ex = u / np.linalg.norm(u)
    axes = np.stack([ex, np.cross(normal, ex), normal], 1)
    h = np.vstack([np.asarray(p["controls"], float) for p in parents.values()])
    if not np.all(h[:, 3] > 0):
        raise ValueError("requires positive geometric weights")
    points = h[:, :3] / h[:, 3:]
    ref = points[0]
    coords = (points - ref) @ axes
    lo = coords.min(0)
    size = coords.max(0) - lo
    if count is None:
        # Keep the entire bounding grid below 16,500 free components.
        for count in range(21, 2, -1):
            nx, ny, nz = np.maximum(3, np.rint(count * size / size.max()).astype(int))
            if (nx + 2) * (ny + 2) * (nz + 1) <= 5500:
                break
    if np.any(size <= 0) or count < 3:
        raise ValueError("empty domain or insufficient resolution")
    for c, k, t in faces:
        shape = np.array(c["field_degrees"]) + 1
        face = np.take(np.array(c["field_xyz"]).reshape(*shape, 3), -t, axis=k)
        if np.max(abs((face - ref) @ normal - lo[2])) > 1e-10 * size.max():
            raise OutsideProfile("requires one exterior planar base clamp")
    n = np.maximum(3, np.rint(count * size / size.max()).astype(int))
    return dict(n=n, axes=axes, h=size / n, origin=ref + axes @ lo)


def extension(frame, moments, threshold):
    """Choose strong functions by smooth integrated support, then extend Q2."""
    from scipy.ndimage import maximum_filter

    n = frame["n"]
    ids = indices(np.indices(n).reshape(3, -1).T, n)
    # Normalize each nonnegative basis integral by its value on the whole
    # grid, including the truncated supports on the six sides of the box.
    C = np.array([[0.5, 0.5, 0.0], [-1.0, 1.0, 0.0], [0.5, -1.0, 0.5]])
    M = moments.reshape(-1, 5, 5, 5)[:, :3, :3, :3].reshape(-1, 27)
    mass = M @ np.kron(np.kron(C, C), C) / np.prod(frame["h"])
    total = np.array([1.0, 4.0, 1.0]) / 6
    full = np.tile(np.kron(np.kron(total, total), total), len(ids))
    ratio = np.bincount(ids.ravel(), mass.ravel()) / np.bincount(ids.ravel(), full)
    filled = moments[:, 0] > 0
    strong = ratio >= threshold
    inside = np.argwhere(strong[ids].all(1).reshape(n))
    if not len(inside):
        raise ValueError("no resolved polynomial stencil")
    good = np.flatnonzero(strong)
    # Cover small slivers adjacent to the sampled domain as well.
    active = np.unique(ids[maximum_filter(filled.reshape(n), size=3).ravel()])
    weak = np.setdiff1d(active, good)
    nodes = np.stack(np.unravel_index(weak, n + 2), 1)
    # Equidistant stencils are frequent on a lattice. Use ALL nearest
    # donors, independent of tree ordering and of whether a quadrature point
    # happened to land in a small sliver. Use the center spline's integrated
    # support as the material weight and suppress large extrapolation rows.
    tree = cKDTree(inside)
    dist = tree.query(nodes - 1)[0]
    if np.any(dist > 4):
        raise ValueError("no nearby resolved material")
    near = tree.query_ball_point(
        nodes - 1, np.nextafter(dist, np.inf), return_sorted=True
    )
    target = np.repeat(np.arange(len(weak)), [len(row) for row in near])
    anchor = inside[np.fromiter((k for row in near for k in row), dtype=int)]
    # The cardinal coefficient of x^2 is (i-1/2)^2-1/4.
    # Consequently the coefficient sequence is quadratic too.
    a = nodes[target] - anchor
    w = np.stack([(a - 1) * (a - 2) / 2, a * (2 - a), a * (a - 1) / 2], 2)
    rows = np.einsum("ni,nj,nk->nijk", *w.transpose(1, 0, 2)).reshape(len(a), 27)
    cols = indices(anchor, n)
    weight = ratio[np.ravel_multi_index((anchor + 1).T, n + 2)] ** 2 / (rows**2).sum(1)
    rows *= (weight / np.bincount(target, weight)[target])[:, None]
    i = np.r_[good, np.repeat(weak[target], 27)]
    j = np.r_[good, cols.ravel()]
    vals = np.r_[np.ones(len(good)), rows.ravel()]
    ext = sparse.csr_matrix(
        (vals, (i, np.searchsorted(good, j))), shape=(int(np.prod(n + 2)), len(good))
    )
    ext.eliminate_zeros()
    return ext, good


def clamp(ext, good, n):
    # Uniform cardinal basis at z=0 has values (1/2,1/2,0).
    plane = good % (n[2] + 2) == 0
    free = good[~plane]
    col = np.searchsorted(free, good + plane)
    if not np.array_equal(free[col], good + plane):
        raise ValueError("missing clamp partner")
    reduction = sparse.csr_matrix(
        (np.where(plane, -1.0, 1.0), (np.arange(len(good)), col)),
        shape=(len(good), len(free)),
    )
    # Slave coefficients on the base must obey the same trace after extension.
    index = np.arange(ext.shape[0])
    base = index % (n[2] + 2) == 0
    return sparse.diags(np.where(base, -1.0, 1.0)) @ (ext @ reduction)[index + base]


def gauss(n, q):
    a, w = np.polynomial.legendre.leggauss(q)
    return ((np.arange(n)[:, None] + (a + 1) * 0.5) / n).ravel(), np.tile(
        w / (2 * n), n
    )


def uniform_rules(c, frame, q, face=None):
    """Composite native Gauss. No inversion of the geometric derivative."""
    deg = np.array(c["field_degrees"])
    net = np.array(c["field_xyz"])
    pts = ((net - frame["origin"]) @ frame["axes"] / frame["h"]).reshape(*(deg + 1), 3)
    rules = []
    for k, d in enumerate(deg):
        if face is not None and face[0] == k:
            rules.append((np.array([face[1]], float), np.ones(1)))
        else:
            length = np.linalg.norm(np.diff(pts, axis=k), axis=-1).sum(axis=k).max()
            rules.append(gauss(max(1, int(np.ceil(length - 1e-9))), q))

    return rules


def native_rule(c, frame, q, face=None):
    rules = uniform_rules(c, frame, q, face)
    deg = np.array(c["field_degrees"])
    net = np.array(c["field_xyz"])
    # Bound scratch memory independently of the size of one CAD span.
    def blocks(rule):
        x, w = rule
        return [(x[i : i + 64], w[i : i + 64]) for i in range(0, len(x), 64)]

    for block in product(*map(blocks, rules)):
        yield evaluate_rule(c, deg, net, block, face)


def tensor_factors(c, deg, net, rules):
    # Sum factorisation on the homogeneous geometry control net.
    factors = []
    for (x, _), d in zip(rules, deg):
        inv = np.linalg.inv(np.vander(np.linspace(0, 1, d + 1), increasing=True))
        factors.append(
            [
                np.vander(x, d + 1, increasing=True) @ inv,
                np.vander(x, d, increasing=True)
                @ (np.arange(1, d + 1)[:, None] * inv[1:]),
            ]
        )
    weights = np.array(c["field_weights"])
    H = (np.column_stack((net - net[0], np.ones(len(net)))) * weights[:, None]).reshape(
        *(deg + 1), 4
    )

    return factors, H


def tensor_map(c, deg, net, rules):
    factors, H = tensor_factors(c, deg, net, rules)

    def value(axis):
        return np.einsum(
            "ia,jb,kc,abcd->ijkd",
            *[f[int(k == axis)] for k, f in enumerate(factors)],
            H,
            optimize=True,
        ).reshape(-1, 4)

    y = value(None)
    if np.any(y[:, 3] <= 0):
        raise ValueError("invalid homogeneous denominator")
    x = y[:, :3] / y[:, 3:]

    def tangent(axis):
        b = value(axis)
        return (b[:, :3] - x * b[:, 3:]) / y[:, 3:]

    return x + net[0], tangent


def evaluate_rule(c, deg, net, rules, face):
    x, tangent = tensor_map(c, deg, net, rules)
    if face is None:
        det = np.einsum("ij,ij->i", tangent(0), np.cross(tangent(1), tangent(2)))
    else:
        det = np.linalg.norm(
            np.cross(tangent((face[0] + 1) % 3), tangent((face[0] + 2) % 3)), axis=1
        )
    if not np.all(np.isfinite(det) & (det > 0)):
        raise ValueError("nonpositive native measure")
    w = np.einsum("i,j,k->ijk", *[z[1] for z in rules]).ravel()
    return x, w * det


def moments(frame, cells, q):
    # Products of two physical gradients have coordinate degree <=4.
    n = frame["n"]
    m = np.zeros((np.prod(n), 125))
    samples = 0
    for x, w in (b for c in cells for b in native_rule(c, frame, q)):
        ijk, t = locate(frame, x)
        samples += len(t)
        ids = np.ravel_multi_index(ijk.T, n)
        p = np.stack([np.ones_like(t), t, t * t, t**3, t**4], 2)
        order = ids.argsort()
        starts = np.r_[0, np.flatnonzero(np.diff(ids[order])) + 1]
        a, b, d = p[order].transpose(1, 0, 2)
        yz = np.einsum("ij,ik->ijk", b, d).reshape(len(t), 25)
        a *= w[order, None]
        for lo, hi in zip(starts, np.r_[starts[1:], len(t)]):
            m[ids[order[lo]]] += (a[lo:hi].T @ yz[lo:hi]).ravel()
    return m, samples


def stencil_blocks(m, vox, ids, coef, size, kernel=None):
    """Scatter the symmetric element by its tensor offset, before THB projection.

    One level uses distinct unit cells with cardinal nodes ordered by OFF.
    For fixed local node k, row[:,k] is injective. For a fixed row node,
    a relative lattice offset identifies exactly one column. Thus no pair
    in one scatter aliases, even with holes in the active numbering.
    """
    pitch = 2 * OFF.max() + 1
    d = OFF @ np.array([pitch**2, pitch, 1])
    offset = d[None, :] - d[:, None]
    shape = (size // 3, int(d.max()) + 1)
    # Only the upper half is needed. Half the diagonal before mirroring.
    i, j = np.triu_indices(27)
    c = coef.reshape(125, 27, 3, 27, 3).transpose(0, 1, 3, 2, 4)
    c = (c + c.transpose(0, 2, 1, 4, 3)) * 0.5
    c[:, np.arange(27), np.arange(27)] *= 0.5
    c = np.ascontiguousarray(c[:, i, j]).reshape(125, -1)
    if kernel is not None:
        return physical_action.stencil(kernel, size, m[vox], ids, c)
    col = np.full(shape, -1, np.int32)
    blocks = np.zeros((*shape, 3, 3))
    for begin in range(0, len(ids), 2048):
        r = slice(begin, begin + 2048)
        row = ids[r]
        data = (m[vox[r]] @ c).reshape(len(row), -1, 3, 3)
        pos = 0
        for k in range(27):
            x = row[:, k, None]
            off = offset[k, k:]
            col[x, off] = row[:, k:]
            blocks[x, off] += data[:, pos : pos + len(off)]
            pos += len(off)
    ok = col >= 0
    ptr = np.r_[0, np.cumsum(ok.sum(1))].astype(np.int32)
    block = sparse.bsr_matrix((blocks[ok], col[ok], ptr), shape=(size, size))
    return block + block.T


def assemble(frame, mat, m, numbering=None, *, stencil=False, kernel=None):
    n, h = frame["n"], frame["h"]
    vox = np.flatnonzero(m[:, 0] > 0)
    if numbering is None:
        ids = indices(np.stack(np.unravel_index(vox, n), 1), n)
        size = np.prod(n + 2) * 3
    else:
        ids = numbering[vox]
        size = (int(numbering.max()) + 1) * 3
    # Interpolate the stiffness integrand exactly in Q4.
    t = grid(*([np.linspace(0, 1, 5)] * 3))
    _, g = shapes(t, h)
    values = np.array([stiffness(a[None, :, :], np.ones(1), mat).ravel() for a in g])
    v = np.vander(np.linspace(0, 1, 5), increasing=True)
    coef = np.linalg.solve(np.kron(np.kron(v, v), v), values)
    # Limit the dense stencil workspace on fragmented grids.
    if stencil and size // 3 <= 80000:
        return stencil_blocks(m, vox, ids, coef, size, kernel)
    K = sparse.csr_matrix((size, size))
    batch = 256 if numbering is None else 1024
    for start in range(0, len(ids), batch):
        r = slice(start, start + batch)
        dofs = (ids[r, :, None] * 3 + np.arange(3)).reshape(-1, 81)
        data = m[vox[r]] @ coef
        K += sparse.coo_matrix(
            (
                data.ravel(),
                (np.repeat(dofs, 81, axis=1).ravel(), np.tile(dofs, (1, 81)).ravel()),
            ),
            shape=K.shape,
        ).tocsr()
    return (K + K.T) * 0.5


def field(model, x, mat):
    if "thb" in model:
        from physical_thb import evaluator

        return evaluator(model)(x, mat)
    frame = model["frame"]
    h = np.array(frame["h"])
    axes = np.array(frame["axes"])
    n = np.array(frame["n"])
    ijk, t = locate(frame, x)
    v, d = shapes(t, h)
    U = np.asarray(model["coefficients"])[indices(ijk, n)]
    return elastic_field(axes, v, d, U, mat)


def elastic_field(axes, v, d, U, mat):
    u = np.einsum("ni,nij->nj", v, U)
    g = axes @ (U.transpose(0, 2, 1) @ d) @ axes.T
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
    return u @ axes.T, stress


def sampler(sol):
    """Expose the physical field to the existing one-sided diagnostics."""
    model = dict(sol, coefficients=np.asarray(sol["coefficients"]))

    if "thb" in model:
        from physical_thb import evaluator

        sample = evaluator(model)
    else:

        def sample(x, mat):
            return field(model, x, mat)

    def evaluate(c, x, mat):
        v, _, j = basis(c, x)
        xyz = v @ c["field_xyz"]
        u, sigma = sample(xyz, mat)
        return xyz, u, sigma, j

    return evaluate


def check_partition(parents, cells):
    """Require one complete tensor product of native span restrictions per parent."""
    if set(parents) != {c["native_parent_id"] for c in cells}:
        raise ValueError("parent coverage")
    for key, p in parents.items():
        group = [c["domain"] for c in cells if c["native_parent_id"] == key]
        axes = []
        for k, knots in enumerate(p["knots"]):
            values = sorted({x for d in group for x in d[k]})
            if (
                values[0] != knots[0][0] / knots[0][1]
                or values[-1] != knots[-1][0] / knots[-1][1]
            ):
                raise ValueError("incomplete parent domain")
            axes.append(list(zip(values, values[1:])))
        if (
            np.prod(list(map(len, axes))) != len(group)
            or len({tuple(map(tuple, d)) for d in group}) != len(group)
            or any(tuple(d[k]) not in axes[k] for d in group for k in range(3))
        ):
            raise ValueError("incomplete or overlapping partition")


def check_plane(cells, faces, frame):
    clamped = {(id(c), k, t) for c, k, t in faces}
    for c in cells:
        shape = np.array(c["field_degrees"]) + 1
        z = (
            (np.array(c["field_xyz"]) - frame["origin"]) @ frame["axes"][:, 2]
        ).reshape(shape)
        for k, t in product(range(3), range(2)):
            if (
                np.max(abs(np.take(z, -t, axis=k)))
                <= 1e-10 * max(frame["h"] * frame["n"])
                and (id(c), k, t) not in clamped
            ):
                raise OutsideProfile("unselected face on clamp plane")


def prepare_grid(body, cells, job, count, q, threshold):
    (support,) = job["supports"]
    (load,) = job["loads"]
    if support["components"] != [0, 1, 2] or any(
        set(x["select"]) != {"feature"} for x in [load, support]
    ):
        raise ValueError("one complete base clamp and one full-feature load required")
    if support["select"] == load["select"]:
        raise ValueError("load on clamped feature")
    parents = {p["id"]: p for p in body["parents"]}
    if (
        q < 4
        or not 0 < threshold < 1
        or job["plan"]["steps"]
        or job["formulation"] != "displacement"
    ):
        raise ValueError(
            "expected q >= 4, cut ratio in (0,1), displacement and empty refinement plan"
        )
    mat = job["material"]
    if not (mat["young_mpa"] > 0 and -1 < mat["poisson"] < 0.5):
        raise ValueError("invalid elastic material")
    cells = [
        dict(
            native_parent_id=c["native_parent_id"],
            domain=c["domain"],
            rails=c.get("rails", []),
        )
        for c in cells
    ]
    check_partition(parents, cells)
    # A single ambient space would otherwise couple disconnected components.
    graph = [set() for _ in cells]
    for (a, _, _), (b, _, _), _, _ in face_pairs(body, cells):
        graph[a].add(b)
        graph[b].add(a)
    reached = set()
    todo = {0}
    while todo:
        i = todo.pop()
        reached.add(i)
        todo.update(graph[i] - reached)
    if len(reached) != len(cells):
        raise ValueError("disconnected material")
    for c in cells:
        prepare(parents[c["native_parent_id"]], c)
    faces = list(boundary(body, cells, support["select"]["feature"]))
    if not faces:
        raise ValueError("empty clamp")
    frame = make_frame(parents, faces, count)
    check_plane(cells, faces, frame)
    return cells, frame


def solve(body, cells, job, count, q, threshold, *, volume_rule=moments, diagnostics=None):
    from time import monotonic

    start = monotonic()
    cells, frame = prepare_grid(body, cells, job, count, q, threshold)
    (load,) = job["loads"]
    n = frame["n"]
    print(n, frame["h"], flush=True)
    m, samples = volume_rule(frame, cells, q)
    print(
        "integration",
        samples,
        m[:, 0].sum(),
        monotonic() - start,
        flush=True,
    )
    ext, good = extension(frame, m, threshold)
    P = sparse.kron(clamp(ext, good, n), sparse.eye(3), format="csr")
    force = np.zeros((np.prod(n + 2), 3))
    area = 0.0
    faces = boundary(body, cells, load["select"]["feature"])
    for x, w in (
        b
        for c, k, t in faces
        for b in native_rule(c, frame, max(q, job["order"]), (k, t))
    ):
        ijk, xi = locate(frame, x)
        v, _ = shapes(xi, frame["h"])
        force += np.outer(
            np.bincount(
                indices(ijk, n).ravel(), (w[:, None] * v).ravel(), minlength=len(force)
            ),
            np.array(load["vector_mpa"]) @ frame["axes"],
        )
        area += w.sum()
    if not np.linalg.norm(force):
        raise ValueError("no applied load")
    K = assemble(frame, job["material"], m)
    A = (P.T @ K @ P).tocsc()
    b = P.T @ force.ravel()
    print("assembled", len(b), A.nnz, monotonic() - start, flush=True)
    if not np.linalg.norm(b) > 0:
        raise ValueError("no load in free space")
    with Session() as solver:
        if solver.mode == "mkl":
            A = (A + A.T) * 0.5
        u = solver.solve(A, b)
    U = P @ u
    res = K @ U - force.ravel()
    rel = np.linalg.norm(P.T @ res) / np.linalg.norm(b)
    if not rel < 1e-8:
        raise ValueError(f"residual {rel}")
    if not np.linalg.norm(
        res.reshape(-1, 3).sum(0) + force.sum(0)
    ) < 1e-8 * np.linalg.norm(force.sum(0)):
        raise ValueError("force balance")
    result = dict(
        field_basis="experimental_physical_q2",
        frame={k: v.tolist() for k, v in frame.items()},
        coefficients=U.reshape(-1, 3).tolist(),
        order=q,
        load_order=max(q, job["order"]),
        samples=samples,
        free_dofs=len(u),
        relative_residual=rel,
        strain_energy_n_mm=float(U @ (K @ U) / 2),
        applied_force_n=(force.sum(0) @ frame["axes"].T).tolist(),
        reaction_force_n=(res.reshape(-1, 3).sum(0) @ frame["axes"].T).tolist(),
        volume_mm3=float(m[:, 0].sum()),
        area_mm2=float(area),
        threshold=threshold,
        seconds=monotonic() - start,
    )
    print({k: v for k, v in result.items() if k != "coefficients"}, flush=True)
    if diagnostics is not None:
        probes = diagnostics.skin(body, cells, job, frame)
        diagnostics.estimate_uniform(frame, m, result, probes, job["material"])
        result["seconds"] = monotonic() - start
    result["sampled_cells"] = cells
    return result


def inputs(folder):
    return {
        name: hashlib.sha256((folder / (name + ".json")).read_bytes()).hexdigest()
        for name in ("feature", "job")
    }


def load_trial(path):
    sol = json.loads(path.read_bytes())
    if sol["inputs"] != inputs(path.parent):
        raise ValueError("the geometry or the mechanical job changed")
    return sol


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("count", type=int)
    parser.add_argument("q", type=int)
    parser.add_argument("--threshold", type=float, default=0.01)
    parser.add_argument(
        "--certifier", type=Path, default=Path("target/physical-grid-cells")
    )
    args = parser.parse_args()

    def read(name):
        return json.loads((args.folder / (name + ".json")).read_bytes())

    digests = inputs(args.folder)
    plan = subprocess.check_output(
        [args.certifier, args.folder / "feature.json"], text=True
    )
    sol = solve(
        read("feature")["body"],
        [json.loads(row) for row in plan.splitlines()],
        read("job"),
        args.count,
        args.q,
        args.threshold,
    )
    if digests != inputs(args.folder):
        raise ValueError("inputs changed during solve")
    sol["inputs"] = digests
    (args.folder / f"grid{args.count}q{args.q}.json").write_text(
        json.dumps(sol, allow_nan=False)
    )
