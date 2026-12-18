"""Conforming cubic sweep atlases in a local material frame, after geometry audit."""

from collections import defaultdict
from fractions import Fraction
import numpy as np
from scipy.interpolate import BPoly
from residual_sweep import audit
from wall_first.kernel import trace
from cubic_maps import grid, maps, shape
from mixed_curvature import plan


def read(path):
    if not __debug__:
        raise RuntimeError("extraction checks require assertions")
    _, _, _, (points, rows, _), _ = audit.read(path)
    links = [
        tuple(map(int, r.split()[1:4]))
        for r in path.read_text().splitlines()
        if r.startswith("A ")
    ]
    return Atlas(points, rows, links)


def sides(rows, links):
    right = {b for a, b, k in links if k == 0 and len(rows[b]) == 40}
    tags = {}
    faces = defaultdict(list)
    for i, rs in rows.items():
        if len(rs) not in (40, 64):
            raise ValueError("not a cubic box or prism")
        prism = len(rs) == 40
        flip = i in right
        for k, high in np.ndindex(3, 2):
            if prism and k == 0 and high == flip:
                continue
            side = (i, k, high)
            tags[side] = (k, high ^ (flip and k != 2))
            if prism and k == 2:
                face = rs[3 * high :: 4]
            else:
                face = trace(rs, k, high, flip)[0]
            key = tuple(tuple(sorted(r.items())) for r in face)
            faces[key].append(side)
    expected = set()
    for group in faces.values():
        if len(group) == 1:
            continue
        if len(group) != 2:
            raise ValueError("nonmanifold trace")
        a, b = sorted(group, key=lambda s: -s[2])
        if (
            a[0] == b[0]
            or a[1] != b[1]
            or a[2] != 1
            or b[2] != 0
            or (a[1] == 2 and len(rows[a[0]]) == 40)
        ):
            raise ValueError("unsupported trace orientation")
        expected.add((a[0], b[0], a[1]))
    if len(links) != len(expected) or set(links) != expected:
        raise ValueError("incomplete or incompatible interface ledger")
    adj = defaultdict(set)
    for a, b, k in links:
        adj[a].add(b)
        adj[b].add(a)
    todo = [next(iter(rows))]
    seen = set()
    while todo:
        i = todo.pop()
        if i not in seen:
            seen.add(i)
            todo.extend(adj[i] - seen)
    if len(seen) != len(rows):
        raise ValueError("disconnected volume graph")
    return {f[0]: tags[f[0]] for f in faces.values() if len(f) == 1}, right


def net(rs, points):
    if any(not r or min(r.values()) < 0 or sum(r.values()) != 1 for r in rs):
        raise ValueError("invalid extraction row")
    return np.array(
        [
            [sum(Fraction(t) * points[j][k] for j, t in row.items()) for k in range(4)]
            for row in rs
        ],
        object,
    )


def nodal(net):
    # Duffy: lambda=(1-u,u(1-v),uv). Each homogeneous component remains
    # degree <=3 separately in u,v,w, so the existing tensor rule applies.
    t = np.linspace(0, 1, 4)
    u = grid(t, t, t)
    if len(net) == 40:
        u[:, 1] *= u[:, 0]
    h = np.asarray(net, float)
    if not np.isfinite(h).all() or np.any(h[:, 3] <= 0):
        raise ValueError("invalid homogeneous net")
    x, _, w = maps(shape(u, len(h)), h)
    return dict(field_degrees=[3] * 3, field_weights=w[:, 0], field_xyz=x)


class Atlas:
    def __init__(self, points, rows, links):
        if not rows or any(len(v) != 4 or v[-1] <= 0 for v in points.values()):
            raise ValueError("empty atlas or nonpositive weight")
        self.exposed, self.right = sides(rows, links)
        self.links = tuple(links)
        self.nets = {i: net(rs, points) for i, rs in rows.items()}
        p = np.vstack(list(self.nets.values()))
        corners = p[:, :3] / p[:, 3:]
        self.lo = corners.min(0)
        self.size = np.array(corners.max(0) - self.lo, float)
        if not np.all(np.isfinite(self.size) & (self.size > 0)):
            raise ValueError("invalid box")
        for h in self.nets.values():
            h[:, :3] -= self.lo * h[:, 3:]
        self.cells = {i: nodal(h) for i, h in self.nets.items()}
        self.caps = [[], []]
        top = corners[:, 2].max() - self.lo[2]
        for (i, k, z), face in self.exposed.items():
            h = self.nets[i]
            if len(h) == 40 and k == 2:
                surf = h[3 * z :: 4]
            else:
                surf = (
                    np.asarray(trace(list(h), k, z, i in self.right)[0])
                    if len(h) == 64
                    else self.prism_face(i, k, z)
                )
            for j, height in enumerate((0, top)):
                if np.all(surf[:, 2] == height * surf[:, 3]):
                    self.caps[j].append((i, *face))
        if not all(self.caps):
            raise ValueError("missing planar terminal face")

    def prism_face(self, i, k, z):
        h = self.nets[i]
        ids = trace([{j: 1} for j in range(len(h))], k, z, i in self.right)[0]
        return h[[next(iter(r)) for r in ids]]

    def markers(self, pitch):
        # Lateral walls: sweep and depth as parameters. Use the actual
        # projected rational rail, not the speed of its parametrization.
        for (i, k, side), _ in self.exposed.items():
            if k != 1:
                continue
            h = np.array(self.nets[i], float)
            if len(h) == 64:
                face = h.reshape(4, 4, 4, 4)[:, 3 * side]
            else:
                ids = [0, 2, 5, 9] if side != (i in self.right) else [0, 1, 3, 6]
                face = h.reshape(10, 4, 4)[ids]
            for line in (0, -1):
                rail = face[:, line][:, [0, 2, 3]]
                poly = BPoly(rail[:, None, :], [0.0, 1.0])
                length = np.linalg.norm(
                    np.diff(rail[:, :2] / rail[:, 2:], axis=0), axis=1
                ).sum()
                n = max(32, int(np.ceil(64 * length / pitch)))
                if n > 100000:
                    raise ValueError("wall sampling budget exceeded")
                t = (np.arange(n) + 0.5) / n
                a, b, c = (poly(t, nu=j) for j in range(3))
                p = a[:, :2] / a[:, 2:]
                d = (b[:, :2] - p * b[:, 2:]) / a[:, 2:]
                e = (c[:, :2] - p * c[:, 2:] - 2 * d * b[:, 2:]) / a[:, 2:]
                speed = np.linalg.norm(d, axis=1)
                if not np.all(speed > 0):
                    raise ValueError("unresolved wall tangent")
                sign = (2 * side - 1) * (-1 if i in self.right else 1)
                curvature = sign * (d[:, 0] * e[:, 1] - d[:, 1] * e[:, 0]) / speed**3
                use = curvature * pitch > 1e-6
                if use.any():
                    yield np.column_stack(
                        (p[use], np.zeros((use.sum(), 2)), curvature[use])
                    )

    def hierarchy(self, count, depth, budget):
        if not 3 <= count <= 128 or not 1 <= depth <= 6 or budget <= 0:
            raise ValueError("invalid grid or budget")
        n = np.maximum(3, np.rint(count * self.size / self.size.max()).astype(int))
        if n.prod() > 80000:
            raise ValueError("base grid too large")
        f = dict(origin=np.zeros(3), axes=np.eye(3), n=n, h=self.size / n)
        bends = list(self.markers(min(f["h"][::2])))
        if not bends:
            raise ValueError("no exposed concave lateral rail")
        marks = np.vstack(bends)
        return plan(f, marks, np.ones(len(marks)), depth, budget, graded=True)
