"""Experimental interior extension of a shared physical first derivative."""

import json, sys
from itertools import product
from pathlib import Path
import numpy as np
from scipy import sparse
from trace_jets import basis, face_pairs, evaluate


def plan(body, sol, graded=False, transverse=False):
    cells = sol["sampled_cells"]
    selected = {
        frozenset([tuple(x[:3]), tuple(x[3:])])
        for k in ("verified_base_pairs", "sampled_extra_pairs")
        for x in sol[k]
    }
    parents = {p["id"]: p for p in body["parents"]}
    center = np.full((1, 3), 0.5)
    jac = np.stack([geometry(parents, c, center)[0] for c in cells])
    h = 1 / np.linalg.norm(np.linalg.inv(jac), axis=2)
    result = {}
    for a, b, o, _ in face_pairs(body, cells):
        if frozenset((a, b)) in selected:
            continue

        def incident(f):
            i, k, s = f
            return any((k, s) in map(tuple, rail) for rail in cells[i]["rails"])

        # A donor with a singular side needs a regular receiver.
        if incident(a) or incident(b):
            donor, other = (a, b) if incident(a) else (b, a)
            c = cells[other[0]]
            if (
                not transverse
                or len(cells[donor[0]]["rails"]) != 1
                or c["rails"]
                or c.get("singular_vertex")
                or c.get("singular_corners")
            ):
                continue

        def admissible(f):
            i, k, s = f
            c = cells[i]
            return (
                not incident(f)
                and not (c.get("singular_vertex") or c.get("singular_corners"))
                and (not c["rails"] or "rail_coefficients" in c)
            )

        def recipient(f):
            cell = cells[f[0]]
            rails = cell["rails"]
            if not rails:
                return admissible(f)
            # A single transverse rail ends at an isolated corner of the
            # open face. Neither incident chart is evaluated at that point.
            return (
                transverse
                and len(rails) == 1
                and not cell.get("singular_corners")
                and not cell.get("singular_vertex")
                and all(axis != f[1] for axis, _ in rails[0])
            )

        fallback = not (admissible(a) and admissible(b))
        if fallback and not (graded and (recipient(a) or recipient(b))):
            continue

        def cost(f):
            i, k, _ = f
            return h[i, k] / min(h[i]), h[i, k]

        reverse = (not recipient(a)) if fallback else cost(b) < cost(a)
        if reverse:
            a, b = b, a
        i, k, s = a
        j, l, t = b
        src = [v for v in range(3) if v != l]
        flip = [o.get("flip_first", False), o.get("flip_second", False)]
        if o.get("swap"):
            src.reverse()
            if reverse:
                flip.reverse()
        if cost(a)[0] > 50 and not graded:
            continue
        result.setdefault(i, []).append((k, s, j, l, t, src, flip))
    return parents, result


def geometry(parents, c, x):
    return evaluate(
        parents[c["native_parent_id"]],
        c,
        x,
        dict(young_mpa=1, poisson=0),
        point_cloud=True,
        stresses=True,
        trace=True,
    )[3]


def mismatch(parents, cells, i, face, uv):
    k, s, j, l, t, src, flip = face
    x = np.insert(uv, k, s, axis=1)
    y = np.empty_like(x)
    y[:, l] = t
    y[:, src] = np.where(flip, 1 - uv, uv)
    a, b = cells[i], cells[j]
    v = np.linalg.solve(
        geometry(parents, b, y), geometry(parents, a, x)[:, :, k : k + 1]
    )
    return np.column_stack([-basis(a, x)[:, :, k], (basis(b, y) @ v)[:, :, 0]])


def decay(parents, cells, i, face, uv):
    k, side, j, l, t, src, flip = face
    cell = cells[i]
    jac = geometry(parents, cell, np.insert(uv, k, side, axis=1))
    inverse = np.linalg.norm(np.linalg.inv(jac), axis=2)
    aspect = np.delete(inverse, k, 1) / inverse[:, k, None]
    terms = (1 + aspect**2) / (uv * (1 - uv)) ** 2
    for rail in cells[j].get("rails", []):
        if (l, t) in map(tuple, rail):
            # For a simple rail the pulled-back normal can grow as 1/r.
            # A width O(r^2) makes its squared integral finite.
            axis, end = next((a, e) for a, e in rail if a != l)
            n = src.index(axis)
            terms[:, n] /= (uv[:, n] - int(bool(end) ^ bool(flip[n]))) ** 2
    return terms.sum(1)


def correction(parents, cells, i, face, x):
    if not np.all((0 < x) & (x < 1)):
        raise ValueError("interior correction requires open-cell samples")
    k = face[0]
    uv, inv = np.unique(np.delete(x, k, 1), axis=0, return_inverse=True)
    # Differentiate the smooth, local normal mismatch along the face.
    step = np.minimum(1e-5, np.minimum(uv, 1 - uv) / 1000)
    shifted = [uv]
    for axis in range(2):
        inc = step * np.eye(2)[axis]
        shifted.extend([uv + inc, uv - inc])
    m, *t = np.split(mismatch(parents, cells, i, face, np.vstack(shifted)), 5)
    slope, *shift = np.split(decay(parents, cells, i, face, np.vstack(shifted)), 5)
    d = x[:, k] - face[1]
    r = (1 - 2 * face[1]) * d
    den = 1 + d * d * slope[inv]
    f = d * (1 - r) ** 2 / den
    dn = (1 - r) * (1 - 3 * r) / den - 2 * (1 - r) ** 2 * (den - 1) / den**2
    g = np.zeros((len(x), m.shape[1], 3))
    g[:, :, k] = m[inv] * dn[:, None]
    for n, a in enumerate(j for j in range(3) if j != k):
        ds = ((shift[2 * n] - shift[2 * n + 1]) / (2 * step[:, n]))[inv]
        df = -f * d * d * ds / den
        g[:, :, a] = (
            df[:, None] * m[inv]
            + f[:, None] * ((t[2 * n] - t[2 * n + 1]) / (2 * step[:, n, None]))[inv]
        )
    return f[:, None] * m[inv], g


def stiffness(g, w, mat):
    mu = mat["young_mpa"] / (2 * (1 + mat["poisson"]))
    lam = 2 * mu * mat["poisson"] / (1 - 2 * mat["poisson"])
    a = g.reshape(len(w), -1)
    m = (a.T @ (a * w[:, None])).reshape(g.shape[1], 3, -1, 3)
    v = lam * m + mu * m.transpose(0, 3, 2, 1)
    v += mu * np.einsum("icjc,ab->iajb", m, np.eye(3))
    return v.reshape(len(v) * 3, -1)


def graded_rule(q, extra):
    """Integrate the entire local difference with a quartic change of variable."""
    r, w = np.polynomial.legendre.leggauss(q)
    rules = [((r + 1) / 2, w / 2)] * 3
    t, v = np.polynomial.legendre.leggauss(2 * q + 1)
    t = (1 + t) / 2
    for k in {f[0] for f in extra}:
        sides = {f[1] for f in extra if f[0] == k}
        d = t**4 / len(sides)
        rules[k] = (
            np.concatenate([d if s == 0 else 1 - d for s in sorted(sides)]),
            np.tile(2 * v * t**3 / len(sides), len(sides)),
        )
    x = np.array(list(product(*(a for a, _ in rules))))
    return x, np.prod(list(product(*(b for _, b in rules))), axis=1)


def matrix(folder, q, graded=False, transverse=False):
    def read(name):
        return json.loads((folder / (name + ".json")).read_bytes())

    sol = read("auto")
    cells = sol["sampled_cells"]
    parents, plans = plan(read("feature")["body"], sol, graded, transverse)
    initial = plan(read("feature")["body"], sol)[1] if graded else plans
    print("cells, joins", len(plans), sum(map(len, plans.values())), flush=True)
    mat = read("job")["material"]
    r, w = np.polynomial.legendre.leggauss(q)
    base_x = np.array(list(product((r + 1) / 2, repeat=3)))
    base_w = np.prod(np.array(list(product(w / 2, repeat=3))), axis=1)
    rows = []
    cols = []
    vals = []
    for i, faces in plans.items():
        cell = cells[i]
        ids = cell["scalar_dofs"]
        unique, inv = np.unique(
            ids + sum([ids + cells[f[2]]["scalar_dofs"] for f in faces], []),
            return_inverse=True,
        )
        extra = [f for f in faces if f not in initial.get(i, [])]
        x, w = graded_rule(q, extra) if extra else (base_x, base_w)
        jac = geometry(parents, cell, x)
        if not np.all(np.linalg.det(jac) > 0):
            raise ValueError("invalid quadrature Jacobian")
        weight = w * np.linalg.det(jac)
        g = np.zeros((len(x), len(unique), 3))
        g[:, inv[:27]] = basis(cell, x)
        back = np.linalg.inv(jac)
        old = stiffness(g @ back, weight, mat)
        for f, local in zip(faces, inv[27:].reshape(-1, 54)):
            dg = correction(parents, cells, i, f, x)[1]
            for a, b in enumerate(local):
                g[:, b] += dg[:, a]
        change = stiffness(g @ back, weight, mat) - old
        idx = (unique[:, None] * 3 + np.arange(3)).ravel()
        rows.append(np.repeat(idx, len(idx)))
        cols.append(np.tile(idx, len(idx)))
        vals.append(change.ravel())
    n = 3 * (1 + max(max(c["scalar_dofs"]) for c in cells))
    if not vals:
        raise ValueError("no eligible open faces")
    m = sparse.coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(n, n),
    ).tocsr()
    m.eliminate_zeros()
    return m, plans


if __name__ == "__main__":
    from trace_solve import solve

    root = Path(sys.argv[1])
    q = int(sys.argv[2])
    transverse = "--transverse" in sys.argv
    graded = "--graded" in sys.argv or transverse
    op, plans = matrix(root, q, graded, transverse)
    solve(
        root,
        "auto",
        extension=(
            op,
            plans,
            ("bounded" if transverse else "graded" if graded else "metric") + str(q),
        ),
    )
