"""Cubic rational cells on a conforming face graph. Numerical pilot only."""

from collections import defaultdict, deque
from copy import deepcopy

import numpy as np
from scipy.interpolate import BSpline
import affine_space as af


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def gauges(cells, pairs):
    """Complete separable rational factors through oriented tangent sheets."""
    graph = defaultdict(list)
    occupied = set()
    for a, b, o, _ in pairs:
        for f in (a, b):
            need(f not in occupied, "reused face")
            occupied.add(f)
        (i, k, _), (j, axis_b, _) = a, b
        x = [r for r in range(3) if r != k]
        y = [r for r in range(3) if r != axis_b]
        if o.get("swap"):
            y.reverse()
        for m, n, key in zip(x, y, ("flip_first", "flip_second")):
            step = -1 if o.get(key) else 1
            graph[i, m].append(((j, n), step))
            graph[j, n].append(((i, m), step))
    factors = {}
    for i, c in enumerate(cells):
        need(list(c["field_degrees"]) == [3] * 3, "expected cubic samples")
        w = np.asarray(c["field_weights"]).reshape(4, 4, 4)
        need(np.all(w > 0), "bad weights")
        w = w / w.flat[0]
        rows = [np.moveaxis(w, k, 0).reshape(4, -1)[:, 0] for k in range(3)]
        need(
            abs(np.einsum("i,j,k->ijk", *rows) - w).max() < 1e-11, "coupled denominator"
        )
        for k, r in enumerate(rows):
            if np.ptp(r) > 1e-11:
                factors[i, k] = r
    pending = deque(factors)
    added = {}
    while pending:
        key = pending.popleft()
        for other, step in graph[key]:
            w = factors[key][::step]
            w = w / w[0]
            if other in factors:
                need(abs(factors[other] - w).max() < 1e-11, "incompatible gauge")
            else:
                factors[other] = added[other] = w
                pending.append(other)
    return added


CUBIC = BSpline([0] * 4 + [1] * 4, np.eye(4), 3)
SAMPLES = np.linspace(0, 1, 4)
B = CUBIC(SAMPLES)
CHANGE = np.kron(np.kron(B, B), B)
INVERSE = np.linalg.inv(CHANGE)


def prepare(source, pairs):
    cells = deepcopy(source)
    added = gauges(cells, pairs)
    for (i, k), w in added.items():
        c = cells[i]
        # Only multiply an affine homogeneous fibre by a quadratic gauge.
        h = (
            np.column_stack([c["field_xyz"], np.ones(64)])
            * np.array(c["field_weights"])[:, None]
        )
        need(
            abs(np.diff(h.reshape(4, 4, 4, 4), 2, axis=k)).max() < 1e-11 * abs(h).max()
            and abs(np.diff(w, 3)[0]) < 1e-11,
            "gauge exceeds degree",
        )
        weight = h[:, 3].reshape(4, 4, 4)
        np.moveaxis(weight, k, 2)[:] *= w
        c["field_weights"] = weight.ravel().tolist()
    # Use the existing oriented C0 equivalence on Bernstein rather than nodal sites.
    for c in cells:
        w = np.asarray(c["field_weights"])
        w = w / w[0]
        h = INVERSE @ (np.column_stack([c["field_xyz"], np.ones(64)]) * w[:, None])
        need(np.all(h[:, 3] > 0), "nonpositive Bernstein weight")
        c["field_xyz"] = (h[:, :3] / h[:, 3:]).tolist()
        c["field_weights"] = h[:, 3].tolist()
    xyz, mixed = af.numbering(cells, pairs)
    need(not mixed, "unmatched trace")
    return cells, xyz, len(added)


def side(cells, f, depth=0, o=None):
    i, k, s = f
    a = np.take(
        np.array(cells[i]["scalar_dofs"]).reshape(4, 4, 4), 3 - depth if s else depth, k
    )
    if o:
        if o.get("swap"):
            a = a.T
        for k, key in enumerate(("flip_first", "flip_second")):
            if o.get(key):
                a = np.flip(a, k)
    return a.ravel()
