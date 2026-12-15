"""Necessary cellwise quadratic-gradient check, without imposing global compatibility."""

import json
from pathlib import Path
import numpy as np
from affine_space import rule, basis
from affine_mixed import collapsed


def audit(cell, q=7, coupled=None):
    net = np.asarray(cell["field_xyz"])
    pts = rule(q, 3)[0]
    v, d, j = basis(cell, pts)
    g = d @ np.linalg.inv(j)
    xyz = v[:, : len(net)] @ (net - net.mean(0))
    i, k = np.triu_indices(3)
    target = xyz[:, i, None] * np.eye(3)[k] + xyz[:, k, None] * np.eye(3)[i]
    target[:, i != k] *= np.sqrt(2)

    def columns(a):
        return (
            (a * np.sqrt(np.linalg.det(j))[:, None, None])
            .transpose(0, 2, 1)
            .reshape(-1, a.shape[1])
        )

    y = columns(target)

    def error(a):
        b = columns(a)
        norms = np.linalg.norm(b, axis=0)
        b = b[:, norms > 0] / norms[norms > 0]
        coeff = np.linalg.lstsq(b, y, rcond=1e-10)[0]
        return float(np.linalg.norm(b @ coeff - y) / np.linalg.norm(y))

    b = g[:, : len(net)]
    if coupled is None:
        return error(b), error(g)
    from physical_products import products

    out = []
    for a in coupled:
        active = a[:, np.unique(a.indices)].toarray()
        grad = np.einsum("ni,qnj->qij", active, b)
        _, full = products(v[:, : len(net)] @ active, grad, xyz)
        out.extend([error(grad), error(full)])
    out.append(error(np.concatenate((grad, g[:, len(net) :]), axis=1)))
    return out


def check(sol, spaces=None):
    uv = rule(5, 2)[0]
    rows = []
    for i, c in enumerate(sol["sampled_cells"]):
        mid = np.linalg.inv(basis(c, np.full((1, 3), 0.5))[2])[0]
        if any(
            collapsed(
                np.linalg.norm(
                    np.linalg.inv(basis(c, np.insert(uv, k, s, axis=1))[2])[:, k],
                    axis=1,
                ),
                np.linalg.norm(mid[k]),
            )
            for k in range(3)
            for s in (0, 1)
        ):
            rows.append(
                (
                    i,
                    *audit(
                        c,
                        coupled=None
                        if spaces is None
                        else [p[ids[i]] for p, ids in spaces],
                    ),
                )
            )
    if not rows:
        raise ValueError("no compressed cells")
    return rows


def rebuild(folder, sol):
    from affine_space import reduce_space, conditions

    body = json.loads((folder / "feature.json").read_bytes())["body"]
    job = json.loads((folder / "job.json").read_bytes())
    cells = [
        {k: v for k, v in c.items() if k not in ("products", "u_mm", "scalar_dofs")}
        for c in sol["sampled_cells"]
    ]
    p, joins, _ = reduce_space(
        body, cells, True, True, matched=sol["diagnostic"].get("matched", False)
    )
    clamped, _ = conditions(body, cells, job, p)
    ids = [c["scalar_dofs"] for c in cells]
    if (
        joins != sol["joins"]
        or clamped.shape[1] * 3 + sol["diagnostic"]["product_modes"] * 3
        != sol["free_dofs"]
    ):
        raise ValueError("basis mismatch")
    return [(p, ids), (clamped, ids)]


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--protect-space", action="store_true")
    parser.add_argument("paths", nargs="+", type=Path)
    args = parser.parse_args()
    for path in args.paths:
        sol = json.loads(Path(path).read_bytes())
        spaces = rebuild(path.parent, sol)
        suffix = ".audit.json"
        if args.protect_space:
            from physical_products import choose, attach

            cells = sol["sampled_cells"]
            for c, ids in zip(cells, spaces[0][1]):
                c.pop("products", None)
                c.pop("u_mm", None)
                c["scalar_dofs"] = ids.copy()
            cl = spaces[1][0]
            attach(cells, cl, *choose(cells, cl, True))
            suffix = ".protected-space.audit.json"
        data = check(sol, spaces)
        print(path, len(data), np.percentile(np.array(data)[:, 1:], [50, 100], axis=0))
        path.with_suffix(suffix).write_text(json.dumps(data, allow_nan=False))
