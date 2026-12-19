"""Boundary-driven construction coordinates, not metric offsets or CAD geometry."""

from dataclasses import dataclass
import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import spsolve
from section_mesh import mesh, oriented, anchors, need, cross


def potential(points, tri, labels):
    # Positive mean-value Laplacian: an affine field is reproduced exactly
    # on an interior star even when some incident angles are obtuse.
    i, j, k = np.concatenate([np.roll(tri, d, axis=1) for d in range(3)]).T
    a, b = points[j] - points[i], points[k] - points[i]
    r, s = np.linalg.norm(a, axis=1), np.linalg.norm(b, axis=1)
    tangent = cross(a, b) / (r * s + (a * b).sum(1))
    need((tangent > 0).all() and np.isfinite(tangent).all(), "invalid interior angles")
    weights = csr_matrix(
        (np.r_[tangent / r, tangent / s], (np.r_[i, i], np.r_[j, k])),
        shape=(len(points),) * 2,
    )
    lap = diags(np.asarray(weights.sum(1)).ravel()) - weights
    free = labels < 0
    phi = (labels == 0).astype(float)
    phi[free] = spsolve(lap[free][:, free], -(lap @ phi)[free])
    residual = np.max(abs((lap @ phi)[free] / lap.diagonal()[free]))
    need(
        residual < 1e-10 and np.all((0 < phi[free]) & (phi[free] < 1)),
        "lost maximum principle",
    )
    return phi


def events(tri, phi, labels):
    # Filter the one-skeleton by max(endpoint values). Track connected
    # components born at holes. A merge marks a topological transition,
    # not a physical equal-distance event. Equal values are ordered by id.
    edges = np.vstack((tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]))
    parent = list(range(len(phi)))
    sets = [{int(t)} if t > 0 else set() for t in labels]

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    result = []
    for a, b in edges[np.argsort(phi[edges].max(1), kind="stable")]:
        s, t = root(a), root(b)
        if s == t:
            continue
        if sets[s] and sets[t] and sets[s].isdisjoint(sets[t]):
            v = int(a if phi[a] >= phi[b] else b)
            need(0 < phi[v] < 1, "unresolved boundary merge")
            result.append((float(phi[v]), v, sorted(sets[s]), sorted(sets[t])))
        parent[t] = s
        sets[s].update(sets[t])
        sets[t].clear()
    need(
        len(result) == labels.max() - 1
        and len({root(i) for i in range(len(phi))}) == 1,
        "incomplete topology",
    )
    return result


def isolines(pts, tri, phi, value, *, provenance=False):
    # Key crossings by mesh edge, not by proximity of floating coordinates.
    need(0 < value < 1 and np.all(phi != value), "level touches a vertex")
    below = phi[tri] < value
    cut = tri[below.any(1) & ~below.all(1)]
    adj = {}
    for t in cut:
        a, b = [
            tuple(sorted((i, j)))
            for i, j in zip(t, (t[1], t[2], t[0]))
            if (phi[i] < value) != (phi[j] < value)
        ]
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    need(adj and all(len(v) == 2 for v in adj.values()), "open level")
    rings = []
    while adj:
        start = key = next(iter(adj))
        path = []
        while True:
            path.append(key)
            a, b = adj.pop(key)
            key = a if a in adj else b
            if key not in adj:
                break
        need(start in (a, b) and len(path) >= 3, "broken cycle")
        i, j = np.array(path).T
        alpha = (value - phi[i]) / (phi[j] - phi[i])
        ring = pts[i] + alpha[:, None] * (pts[j] - pts[i])
        rings.append((ring, path) if provenance else ring)
    return rings


@dataclass
class Guide:
    rims: list
    collars: list
    points: np.ndarray
    tri: np.ndarray
    labels: np.ndarray
    phi: np.ndarray
    merges: list

    def level(self, value):
        if value == 0:
            return self.collars[1:]
        if value == 1:
            return self.collars[:1]
        rings = isolines(self.points, self.tri, self.phi, value)
        expected = len(self.rims) - 1 - sum(t < value for t, *_ in self.merges)
        need(len(rings) == expected, "unexplained level topology")
        return rings


def build(loops, depth, pitch):
    need(
        np.isfinite([depth, pitch]).all() and min(depth, pitch) > 0,
        "invalid width or mesh pitch",
    )
    rims = oriented(loops)
    collars = anchors(rims, depth)
    points, tri, labels = mesh(collars, pitch)
    phi = potential(points, tri, labels)
    return Guide(rims, collars, points, tri, labels, phi, events(tri, phi, labels))
