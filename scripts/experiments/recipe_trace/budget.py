"""Good-prime witnesses on two nested, finite lattices. No sampled zero proofs."""

from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path
import sys
import numpy as np
from scipy import sparse
from domain import Mesh
from physical import evaluate, make, defect, group, lattice, monomials
from src.exact.modular import independent, pivots


def quadratics(m, x, p):
    z = monomials(x, p)
    rows = []
    cases = defaultdict(Counter)
    naked = Counter()
    for c in m.cells:
        pts = (
            np.array(
                [
                    v
                    for v in product((1, 2, 3), repeat=3)
                    if not c.prism or sum(v[:2]) <= 4
                ]
            )
            / 4
        )
        y, _, u, _, _, d = evaluate(c, pts, p)
        q = (u @ z[c.cols] - monomials(y, p)) % p
        if np.any((u @ x[c.cols] - y) % p) or np.any((u.sum(1) - 1) % p):
            raise ValueError("lost affine field")
        tag = ("plug" if c.plug else "retained") + ("-W" if c.prism else "-H")
        rows.append(q)
        cases[tag][str(independent(q, p).sum())] += 1
        naked[tag] += int(d[0].any())
    # rank of the tall six-column matrix; reduce a short basis incrementally
    stack = np.vstack(rows)
    witness = independent(stack, p)
    return dict(
        local_defect_ranks=cases,
        raw_affine_failures=naked,
        global_defect_rank=int(witness.sum()),
        witness_rows=np.flatnonzero(witness).tolist(),
        minor=stack[witness].tolist(),
    )


def assemble(m, p):
    nodes = make(m, p)
    result = quadratics(m, nodes, p)
    vals = []
    indices = []
    lengths = []
    owners = []
    sites = []
    faces = []
    span = defaultdict(Counter)
    for i, pair in enumerate(m.internal):
        tri = len(pair[0][2]) == 3
        grid = lattice(tri, 4)
        coarse = (grid % 2 == 0).all(1)
        order = np.r_[np.flatnonzero(coarse), np.flatnonzero(~coarse)]
        cols, jump, frame, _, _ = defect(pair, grid[order] / 4, p)
        # Tangential products vanish. One non-tangent coordinate component
        # suffices; no division by the Euclidean length of the normal.
        axes = np.cross(frame[:, :, 0], frame[:, :, 1]) % p != 0
        if not axes.any(1).all():
            raise ValueError("singular reduction")
        pick = axes.argmax(1)
        normal = jump[np.arange(len(pick)), :, 1 + pick]
        if np.any((normal @ nodes[cols]) % p) or np.any(normal.sum(1) % p):
            raise ValueError("affine gradient")
        keep = independent(normal, p)
        first = int(keep[: coarse.sum()].sum())
        second = int(keep.sum())
        tag = group(pair)
        span[tag][f"{first}/{second}"] += 1
        faces.append((first, second))
        k, j = np.nonzero(normal[keep])
        indices.append(cols[j])
        vals.append(normal[keep][k, j])
        lengths.append(np.bincount(k, minlength=second))
        owners.extend([i] * second)
        sites.extend(order[keep])
    ptr = np.r_[0, np.concatenate(lengths).cumsum()]
    a = sparse.csr_matrix(
        (np.concatenate(vals), np.concatenate(indices), ptr), shape=(len(owners), m.n)
    )
    result["face_ranks"] = span
    return a, np.array(faces), np.array(owners), np.array(sites), result


def bounds(m, a, f, owner, p, lib):
    inside = np.array([all(c.plug for c, _, _ in pair) for pair in m.internal])
    mantle = np.array([pair[0][0].plug != pair[1][0].plug for pair in m.internal])
    counts = np.bincount(np.concatenate([c.ids for c in m.cells]))
    outside = np.unique(np.concatenate([c.ids for c in m.cells if not c.plug]))
    private = np.flatnonzero(counts == 1)
    plug = np.setdiff1d(np.arange(m.n), outside)
    free = np.setdiff1d(np.arange(m.n), list(m.essential["base"]))
    sliding = np.setdiff1d(free, list(m.essential["top"]))
    coarse = np.arange(len(owner)) - np.r_[0, f[:, 1].cumsum()][owner] < f[owner, 0]
    top = np.unique(
        np.concatenate([c.ids for c in m.cells if "top" in c.tags.values()])
    )

    def run(tag, b):
        print("begin", tag, b.shape, b.nnz, flush=True)
        w = pivots(b, p, lib, b.shape[1] > 20000)
        val = dict(
            columns=b.shape[1],
            rows=b.shape[0],
            rank=len(w),
            dimension_at_most=b.shape[1] - len(w),
        )
        print(tag, val, flush=True)
        return val

    out = {}
    for tag, b in [
        ("private", a[:, private]),
        ("top_neighbourhood", a[:, top]),
        ("plug_internal", a[inside[owner]][:, plug]),
        ("plug_protected", a[~mantle[owner]][:, plug]),
        ("plug_all", a[:, plug]),
        ("coarse", a[coarse]),
        ("fine", a),
        ("clamped", a[:, free]),
        ("travel", a[:, sliding]),
    ]:
        out[tag] = run(tag, b)
    return out


def main(which, prime, folder, library):
    p = int(prime)
    m = Mesh.load(which)
    print(m.base, flush=True)
    a, f, owners, sites, result = assemble(m, p)
    name = Path(folder) / f"{which}-{prime}"
    np.savez_compressed(str(name) + "-faces.npz", ranks=f)
    result.update(base=m.base, prime=p)
    name.with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
    result["bounds"] = bounds(m, a, f, owners, p, library)
    name.with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
