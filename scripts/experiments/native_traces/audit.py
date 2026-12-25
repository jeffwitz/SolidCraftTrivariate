"""Falsification checks on the assembled basis and perturbation support."""

from fractions import Fraction as F
import numpy as np
from field import Element
from native import require, mix
from ties import setup


def verify(c, ids):
    # Independent check of the floating implementation, additional to identities.
    elem = Element(c, ids)
    local = {i: j for j, i in enumerate(elem.gids)}
    eye = np.eye(len(local))
    _, _, base = elem.evaluate(np.array([0.5]), np.array([0.5]))
    worst = np.max(abs(base[2] - eye[local[elem.center]]))
    for (d, t), e in c.edges.items():
        pts = []
        exact = []
        for s in e.segments:
            for i in range(5):
                p = mix(s.a, s.b, F(i, 4))
                weights = s.basis(p)
                pts.append(float(p))
                exact.append(
                    sum(float(w) * eye[local[ids[k]]] for w, k in zip(weights, s.keys))
                )
        args = [np.array(pts), np.array(pts)]
        args[d] = np.full(len(pts), t, dtype=float)
        _, _, (_, _, values) = elem.evaluate(*args)
        worst = max(worst, np.max(abs(values - np.array(exact))))
    require(worst < 1e-11, "edge extension does not realize the identified trace")
    return float(worst)


def signature(cell):
    return [
        (s.a, s.b, tuple(w / s.w[0] for w in s.w))
        for e in cell.edges.values()
        for s in e.segments
    ]


def inspect_case(name, body):
    plan, ids, xy, before, _ = setup(body, 1)
    refined, ids2, xy2, after, change = setup(body, 1, True)
    base = {(c.pid, c.box): c for c in plan}
    removed = (change.pid, change.box)
    require(
        removed in base and len(refined) == len(plan) + 3,
        "unexpected volume propagation",
    )
    touched = {removed}
    for c in refined:
        key = c.pid, c.box
        if key not in base:
            require(
                c.pid == change.pid
                and all(x <= a < b <= y for (x, y), (a, b) in zip(change.box, c.box)),
                "remote child",
            )
        elif signature(c) != signature(base[key]):
            require(key in base[removed].neighbors, "remote field change")
            touched.add(key)
    require(
        set(base) - {(c.pid, c.box) for c in refined} == {removed}, "remote subdivision"
    )
    # Graph distance from the bisected cell on the unmodified element mesh.
    distances = {removed: 0}
    queue = [removed]
    for key in queue:
        for neighbor in base[key].neighbors:
            if neighbor not in distances:
                distances[neighbor] = distances[key] + 1
                queue.append(neighbor)
    err = max(
        verify(c, index)
        for elems, index in [(plan, ids), (refined, ids2)]
        for c in elems
    )
    return dict(
        case=name,
        **before,
        local_nodes=len(xy2),
        local_miss=after["raw_miss"],
        local_pieces=after["pieces"],
        changed_cells=len(touched),
        depth=max(distances[k] for k in touched),
        affected=" ".join(sorted(set(k for k, _ in touched))),
        basis_error=err,
    )
