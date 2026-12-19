"""Read both traces at common parent coordinates, also on hanging sides."""

import json
import sys
from pathlib import Path
import numpy as np
import affine_space as af
from cubic_net import need


def trace(result, i, k, s, points, U, child=None):
    spans, P, _, children, layout, _, _ = result
    axis = layout.get(i)
    t = np.insert(points, k, s, axis=1)
    if child is None:
        idx = np.zeros(len(t), int)
        if axis is not None:
            idx = np.minimum((3 * t[:, axis]).astype(int), 2)
            t[:, axis] = 3 * t[:, axis] - idx
    else:
        idx = np.full(len(t), child)
    samples = []
    for r in np.unique(idx):
        c = spans[children[i][r]]
        sel = np.flatnonzero(idx == r)
        N, d, J = af.basis(c, t[sel])
        rows = c["scalar_dofs"]
        M = P[rows]
        active = np.unique(M.indices)
        T = M[:, active].toarray()
        g = d @ np.linalg.inv(J)
        samples.append((sel, N @ c["field_xyz"], active, N @ T, T.T @ g, U[rows].T @ g))
    return samples


def compare(a, b, material):
    ids = np.unique(np.concatenate([s[2] for s in a + b]))

    def stack(items):
        n = sum(len(s[0]) for s in items)
        x = np.empty((n, 3))
        v = np.zeros((n, len(ids)))
        g = np.zeros((n, len(ids), 3))
        du = np.zeros((n, 3, 3))
        for sel, xyz, active, N, G, D in items:
            x[sel] = xyz
            ij = np.ix_(sel, np.searchsorted(ids, active))
            v[ij] = N
            g[ij] = G
            du[sel] = D
        return x, v, g, du

    x, v, g, d, *rest = stack(a)
    y, w, h, e = stack(b)
    jump = d - e
    if material:
        nu = material["poisson"]
        jump = (
            material["young_mpa"]
            / (2 * (1 + nu))
            * (
                jump
                + jump.transpose(0, 2, 1)
                + np.eye(3)
                * np.trace(jump, axis1=1, axis2=2)[:, None, None]
                * 2
                * nu
                / (1 - 2 * nu)
            )
        )
    norm = np.linalg.norm(jump, axis=(1, 2))
    return [
        abs(x - y).max(),
        abs(v - w).max(),
        abs(g - h).max() / max(abs(g).max(), abs(h).max()),
        abs(d - e).max(),
        norm.max(),
        *x[norm.argmax()],
    ]


def readback(pairs, result, U=None, material=None):
    spans, P, _, children, layout, selected, _ = result
    loaded = U is not None
    if U is None:
        U = np.zeros((P.shape[0], 3))
    uv = af.rule(4, 2)[0]
    groups = {"old_c0": [], "old_c1": [], "fronts": []}
    old = []
    for h, (a, b, o, _) in enumerate(pairs):
        if h not in selected:
            old.append((a, b))
        left = trace(result, *a, uv, U)
        right = trace(result, *b, af.orient(uv, o), U)
        groups["old_c1" if h in selected else "old_c0"].append(
            compare(left, right, material)
        )
    for i, k in layout.items():
        for r in range(len(children[i]) - 1):
            left = trace(result, i, k, 1, uv, U, r)
            right = trace(result, i, k, 0, uv, U, r + 1)
            groups["fronts"].append(compare(left, right, material))
    scale = np.ptp(result[2], axis=0).max()
    summary = {}
    for name, rows in groups.items():
        if not rows:
            continue
        x, v, g, d, *rest = np.max(rows, axis=0)
        summary[name] = dict(
            count=len(rows), gap=x, value=v, relative_gradient=g, du_jump=d
        )
        if loaded and material:
            j = int(np.argmax(np.array(rows)[:, 4]))
            summary[name].update(tensor_jump_mpa=rows[j][4], location_mm=rows[j][5:])
            if name == "old_c0":
                summary[name]["worst_faces"] = old[j]
                summary[name]["layer_axes"] = [layout.get(f[0]) for f in old[j]]
        print(name, summary[name], flush=True)
        need(x < 1e-10 * scale and v < 1e-9, "open trace")
        need(name == "old_c0" or g < 1e-7, "lost first jet")
    return summary


if __name__ == "__main__":
    from crossing import example

    src, pairs, walls, job, result = example(float(sys.argv[1]))
    U = np.load(sys.argv[2]) if len(sys.argv) > 2 else None
    summary = readback(pairs, result, U, job["material"])
    Path("contacts.json").write_text(json.dumps(summary, allow_nan=False))
