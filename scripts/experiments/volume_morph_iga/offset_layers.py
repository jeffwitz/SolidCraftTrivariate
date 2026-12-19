"""Local axial C1 splines over a rational Bernstein face graph."""

from collections import defaultdict
import numpy as np
from scipy import sparse
from cubic_net import prepare, need, CUBIC, CHANGE, side
from fibres import plan
from volume_space import strings


def offsets(a, b):
    # Clamped cubic with two double internal knots. Harmonic mean slopes
    # at both joins give strictly ordered Bernstein ordinates on each span.
    first, m, r = a, 1 - a - b, b
    x = 2 * first * m / (first + m) / 3
    y = 2 * m * r / (m + r) / 3
    points = np.array([0, first / 3, a - x, a + x, 1 - b - y, 1 - b + y, 1 - r / 3, 1])
    need(np.all(np.diff(points) > 0), "unresolved guide separation")
    return points


def refinement():
    coarse = CUBIC.insert_knot(1 / 3, 2).insert_knot(2 / 3, 2)
    from scipy.interpolate import BSpline

    refined = BSpline(coarse.t, np.eye(8), 3).insert_knot(1 / 3).insert_knot(2 / 3)
    return coarse.c, refined.c[np.arange(4)[None, :] + 3 * np.arange(3)[:, None]]


PROLONG, EXTRACT = refinement()


def columns(cells, xyz, E, controls, layout, lines):
    # Replace coarse interior DOFs of live strings. A single global line
    # drives all uses, even for reversed local indices.
    slots = {}
    new = list(controls)
    degree = E.getnnz(axis=0)
    for i, k in layout.items():
        for p, a, b, q in zip(*(side(cells, (i, k, 0), m) for m in range(4))):
            if (a, b) not in lines and (b, a) not in lines or (a, b) in slots:
                continue
            s = offsets(lines.get((a, b), 1 / 3), lines.get((b, a), 1 / 3))
            u, v = E[a].indices, E[b].indices
            need(
                len(u) == len(v) == 1 and (degree[u[0]], degree[v[0]]) == (1, 1),
                "constrained column",
            )
            ids = [u[0], *range(len(new), len(new) + 4), v[0]]
            new.extend([None] * 4)
            for j, t in zip(ids, s[1:-1]):
                new[j] = (1 - t) * xyz[p] + t * xyz[q]
            slots[a, b] = ids
            slots[b, a] = ids[::-1]
    return slots, np.array(new)


def factors(k, c, E, slots, n):
    ids = np.array(c["scalar_dofs"])
    A = E[ids].copy()
    A.resize((64, n))
    if k is None:
        yield A
        return
    pos = np.moveaxis(np.arange(64).reshape(4, 4, 4), k, 0).reshape(4, -1)
    # Extract the three spans, continuing non-live lines by ordinary knot insertion.
    spline = sparse.kron(PROLONG, sparse.eye(16), format="csr") @ A[pos.ravel()]
    spline = spline.tolil()
    for j, (a, b) in enumerate(ids[pos[1:3]].T):
        if (a, b) in slots:
            for r, col in enumerate(slots[a, b], 1):
                spline.rows[16 * r + j] = [int(col)]
                spline.data[16 * r + j] = [1.0]
    spline = spline.tocsr()
    for T in EXTRACT:
        block = sparse.kron(T, sparse.eye(16), format="csr") @ spline
        yield block[np.argsort(pos.ravel())]


def build(source, pairs, walls, pitch):
    cells, base, count = prepare(source, pairs)
    layout, lines, paths = plan(source, cells, base, pairs, walls, pitch)
    need(lines, "no compatible wall strip")
    locked = {p for key in lines for p in key}
    E, controls, selected, _ = strings(cells, pairs, base, locked)
    slots, ctrl = columns(cells, base, E, controls, layout, lines)
    blocks = []
    children = defaultdict(list)
    spans = []
    for i, c in enumerate(cells):
        k = layout.get(i)
        w = np.asarray(c["field_weights"])
        # Constant along a refined axis by admission, same on each child.
        B = CHANGE * w[None, :]
        wc = B.sum(1)
        B = sparse.csr_matrix(B / wc[:, None])
        for block in factors(k, c, E, slots, len(ctrl)):
            V = B @ block
            child = len(spans)
            children[i].append(child)
            spans.append(
                dict(
                    c,
                    field_xyz=(V @ ctrl).tolist(),
                    field_weights=wc.tolist(),
                    scalar_dofs=list(range(64 * child, 64 * (child + 1))),
                )
            )
            blocks.append(V)
    P = sparse.vstack(blocks, format="csr")
    need(
        P.data.min() >= 0 and abs(P.sum(1).A.ravel() - 1).max() < 1e-11,
        "invalid extraction",
    )
    info = dict(
        cells=len(cells),
        gauges=count,
        contacts=len(pairs),
        wall_pairs=len(paths),
        layered=len(layout),
        wall_guides=2 * len(paths),
        transition_guides=2 * (len(layout) - len(paths)),
        live_lines=len(slots) // 2,
        spans=len(spans),
        old_c1=len(selected),
        new_c1=len(spans) - len(cells),
        controls=len(ctrl),
        capped=int(sum(t == 1 / 4 for t in lines.values())),
    )
    return spans, P, ctrl, children, layout, selected, info
