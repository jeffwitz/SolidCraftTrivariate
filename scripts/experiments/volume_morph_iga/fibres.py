"""Trace two-wall strips; compute guide offsets in the local tangent planes."""

from collections import defaultdict
import numpy as np
import affine_space as af
from cubic_net import need, side, SAMPLES


def bands(cells, xyz):
    incident = defaultdict(set)
    eligible = {}
    for i, c in enumerate(cells):
        indices = np.array(c["scalar_dofs"]).reshape(4, 4, 4)
        for p in indices.flat:
            incident[p].add(i)
        if c.get("rails") or c.get("singular_corners") or c.get("singular_vertex"):
            continue
        w = np.asarray(c["field_weights"]).reshape(4, 4, 4)
        for k in range(3):
            lines = np.moveaxis(indices, k, 0)
            if np.ptp(w, axis=k).max() > 1e-11 * w.min():
                continue
            d = np.diff(xyz[lines], axis=0).reshape(-1, 3)
            if np.linalg.norm(d[0]) == 0:
                continue
            u = d[0] / np.linalg.norm(d[0])
            lengths = d @ u
            if np.all(lengths > 0) and np.all(
                np.linalg.norm(d - lengths[:, None] * u, axis=1) < 1e-9 * lengths
            ):
                eligible[i, k] = u
    return incident, eligible


def strips(walls, pairs, eligible):
    adjacent = {f: g for f, g, *_ in pairs} | {g: f for f, g, *_ in pairs}
    need(not adjacent.keys() & walls.keys(), "interior wall label")
    used = set()
    for f in sorted(walls):
        branch = []
        g = f
        while g[:2] in eligible and g[0] not in used:
            i, k, s = g
            if any(j == i for j, _, _ in branch):
                break
            if abs(eligible[f[:2]] @ eligible[i, k]) < 1 - 1e-10:
                break
            branch.append(g)
            other = (i, k, 1 - s)
            if other in walls:
                if walls[f] != walls[other]:
                    used.update(v[0] for v in branch)
                    yield branch, other
                break
            need(other in adjacent, "missing neighbour")
            g = adjacent[other]


def depths(source, face, direction, pitch):
    i, k, s = face
    uv = af.grid(SAMPLES, SAMPLES)
    J = af.basis(source[i], np.insert(uv, k, s, axis=1))[2]
    normal = np.cross(J[:, :, (k + 1) % 3], J[:, :, (k + 2) % 3])
    cosine = normal @ direction / np.linalg.norm(normal, axis=1)
    need(np.all(cosine > 0), "grazing wall")
    return pitch / cosine


def plan(source, cells, xyz, pairs, walls, pitch):
    need(np.isfinite(pitch) and pitch > 0, "offset depth")
    incident, eligible = bands(cells, xyz)
    layout = {}
    requests = defaultdict(list)
    paths = list(strips(walls, pairs, eligible))
    for branch, other in paths:
        # Partition only the end patches. Preserve intermediate material, if any.
        for face in (branch[0], other):
            i, k, s = face
            layout[i] = k
            d = depths(source, face, eligible[i, k], pitch)
            for line, h in zip(zip(*(side(cells, face, m) for m in range(4))), d):
                requests[line[1], line[2]].append(
                    (i, line, h, (walls[branch[0]], walls[other]))
                )
    # A transverse line shared with an ineligible or differently paired
    # neighbour must retain its old cubic, including the field space.
    lines = {}
    for key, rows in requests.items():
        a, b = key
        owners = {i for i, *_ in rows}
        if owners != incident[a] or owners != incident[b]:
            continue
        if len({(line, tags) for _, line, _, tags in rows}) != 1:
            continue
        line = rows[0][1]
        length = np.linalg.norm(xyz[line[0]] - xyz[line[-1]])
        # Limit the guide in thin material; do not promise a process distance.
        lines[key] = min(min(h for _, _, h, _ in rows) / length, 1 / 4)
    return layout, lines, paths
