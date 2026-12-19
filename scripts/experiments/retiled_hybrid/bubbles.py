"""One face-flat rational enrichment on each regular analysis box."""

import affine_space as af
import numpy as np
from atlas import boxes
from run import require
from sites import boundary, gauss, nodes, panels


def sites():
    require(
        "sites.npz", "15ed5d0257d095b79714bdbb92629987f65827dc3be6bc0c7e9793de02c54511"
    )
    return dict(np.load("sites.npz"))


def jet(c, t):
    n, d, j = af.basis(c, t)
    if c["rails"]:
        return np.zeros(len(t)), np.zeros_like(t), j
    # Sum N_i/w_i = 1/W, also after degree elevation.
    inv = 1 / np.asarray(c["field_weights"])
    mid = af.basis(c, np.full((1, 3), 0.5))[0] @ inv
    scale = inv / mid[0]
    f = 4 * t * (1 - t)
    prod = f.prod(1)
    dp = 4 * (1 - 2 * t) * np.roll(f, 1, 1) * np.roll(f, 2, 1)
    h = n @ scale
    dh = np.einsum("ijk,j->ik", d, scale)
    param = prod[:, None] * (2 * h[:, None] * dp + prod[:, None] * dh)
    grad = np.linalg.solve(j.transpose(0, 2, 1), param[:, :, None])[:, :, 0]
    return prod**2 * h, grad, j


def quadrature(cells, layout, q, f):
    r, _ = gauss(1, q)
    records = []
    number = -1
    for c, edges in zip(cells, layout, strict=True):
        data = nodes(c, edges, q, f)
        reg = not c["rails"]
        if reg:
            number += 1
        t = af.grid(*[(e[:-1, None] + np.diff(e)[:, None] * r).ravel() for e in edges])
        _, g, j = jet(c, t)
        if not (np.linalg.det(j) > 0).all():
            raise ValueError("orientation")
        records.append(
            np.column_stack(
                (data, np.full(len(t), number if reg else -1), g @ f["rot"])
            )
        )
    return np.vstack(records)


def main():
    body, cells, job = boxes()
    f = sites()
    name = job["loads"][0]["select"]["feature"]
    load = np.vstack(
        [
            nodes(c, panels(c, f, (k, s)), 16, f, (k, s))
            for c, k, s in boundary(body, cells, name)
        ]
    )
    np.save("load", load)
    layout = [panels(c, f) for c in cells]
    for q in (4, 6):
        a = quadrature(cells, layout, q, f)
        print(q, len(a), a[:, 3].sum(), a[:, 4].max() + 1, flush=True)
        np.save("panels%d" % q, a)


if __name__ == "__main__":
    main()
