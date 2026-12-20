"""Exact witnesses for the replacement on the frozen J3-R solid.

The quarter-disk and staircase identities are in the report. Check their
hypotheses against the actual rational faces, not a sampled triangulation.
"""

from collections import Counter
from itertools import product
import json
from pathlib import Path
import sys
import numpy as np
from src.exact.bernstein import Q, value, restrict
from src.exact.box_bounds import det
from cross_archive import cells
from space import DATA, face
from rim_space import Mixed, trace_panel


DIGEST = "a28ec0f337f32592f09862934e68c6a9da48777cf3692d910dcff208439dcbe8"


def bounds(p, sign):
    """Orthogonal radial direction, vertical leg and one signed miter slope."""
    a, b, c = p.transpose(1, 0, 2)
    z = c[0] - a[0]
    axis = a[1] - a[0]
    w = b - a
    if not z @ z or not axis @ axis or axis @ z or not np.array_equal(c[1] - a[1], z):
        raise ValueError("invalid height or sweep")
    slopes = w @ axis / (axis @ axis)
    radial = w - slopes[:, None] * axis
    if not np.array_equal(*radial) or radial[0] @ z or radial[0] @ radial[0] != z @ z:
        raise ValueError("not a circular meridian")
    if max(slopes**2) * (axis @ axis) > z @ z:
        raise ValueError("steeper than a miter")
    lo = min(Q(1), 1 + slopes[1] - slopes[0])
    hi = max(Q(1), 1 + slopes[1] - slopes[0])
    if lo <= 0:
        raise ValueError("folded station interval")
    r2 = z @ z
    length2 = axis @ axis
    d = det(*[[(v, v) for v in column] for column in (radial[0], z, axis * int(sign))])
    if d <= 0:
        raise ValueError("orientation")
    # Full-map Frobenius bounds; see the closed-domain estimates in report.
    k2 = (16 * r2 + hi**2 * length2) * (7 / r2 + 2 / (lo**2 * length2))
    return d * lo, k2


def leg_check(net, ends, leg, r, t):
    # X-W*L, with L bilinear, has bidegree at most (n+1,m+1).
    # These are exact unisolvent identity checks, not float samples.
    i, j = net.shape[:2]
    for a, b in product(
        [Q(k, i) for k in range(i + 1)], [Q(k, j) for k in range(j + 1)]
    ):
        d = value(value(r, a), b)
        s = value(value(t, a), b)
        z = value((1 - d) * ends[:, 0] + d * ends[:, leg], s)
        h = value(value(net, a), b)
        if h[3] <= 0 or not np.array_equal(h[:3], h[3] * z):
            raise ValueError("retained leg parameterization differs")
    # Check every column of the actual mechanics constraint independently.
    low, high = r.min(), r.max()
    coeff = restrict(np.eye(3, dtype=object) * Q(1), low, high)
    ids = [0, 3, 1] if leg == 1 else [0, 4, 2]
    oracle = np.zeros((3, 3, 6, 3), object)
    for a, b in product(range(3), repeat=2):
        d, s = [value(value(f, Q(a, 2)), Q(b, 2)) for f in (r, t)]
        oracle[a, b, ids, int(2 * s)] = coeff[int(2 * (d - low) / (high - low))]
    raw = trace_panel(leg, r.astype(float), t.astype(int))
    if not np.array_equal(np.vectorize(Q, otypes=[object])(raw), oracle.reshape(9, 18)):
        raise ValueError("inexact subface restriction")
    return low, high


def split_witness(sec):
    from rim_split import partition, FAN

    vertices = np.vectorize(Q, otypes=[object])(partition(sec))
    ratios = []
    estimates = []
    for tri in FAN:
        pts = vertices[list(tri)]
        d = (pts[1:] - pts[0]).T
        mat = np.eye(3, dtype=object) * Q(1)
        mat[:2, :2] = d
        ratio = det(*[[(v, v) for v in column] for column in mat.T])
        if ratio <= 0:
            raise ValueError("inverted restriction")
        ratios.append(ratio)
        f = (d * d).sum()
        estimates.append((1 + f) * (1 + f / (ratio * ratio)))
    if sum(ratios) != 1:
        raise ValueError("incomplete triangle partition")
    return min(ratios), max(estimates)


def audit(m):
    keep = {e for sec in m.sectors for e, *_ in sec.panels}
    nets = {}
    corners = {}
    for e, (cell, _) in enumerate(cells(DATA / "after.jsonl.gz", DIGEST)):
        if e in keep:
            nets[e] = cell.net
        if e in m.removed:
            vertices = cell.net[
                :: len(cell.net) - 1, :: cell.net.shape[1] - 1, :: cell.net.shape[2] - 1
            ]
            for i, h in zip(m.s.mesh.corners[e].flat, vertices.reshape(-1, 4)):
                x = h[:3] / h[3]
                if not np.array_equal(corners.setdefault(i, x), x):
                    raise ValueError("inconsistent endpoint")
    records = []
    split = []
    stars = Counter()
    panels = 0
    for sec in m.sectors:
        ends = np.array([[corners[i] for i in end] for end in sec.ends])
        np.testing.assert_array_equal(ends.astype(float), sec.xyz)
        low, k2 = bounds(ends, sec.signs)
        stars.update(map(tuple, sec.ends))
        legs = {1: [], 2: []}
        for e, side, leg, p, t in sec.panels:
            r = np.vectorize(Q, otypes=[object])(p)
            axial = t.astype(object) * Q(1)
            if not any(
                np.all(np.diff(r, axis=a) == 0)
                and np.all(np.diff(t, axis=1 - a) == 0)
                and set(t.flat) == {0, 1}
                for a in range(2)
            ):
                raise ValueError("not an axis restriction")
            legs[leg].append(leg_check(face(nets[e], side), ends, leg, r, axial))
            panels += 1
        for pair in legs.values():
            (a, b), (c, d) = sorted(pair)
            if not a == 0 < b == c < d == 1:
                raise ValueError("incomplete cover")
        records.append((low, k2, sec.tapered))
        scale, quality = split_witness(sec)
        split.append((scale * low, quality * k2))
    if set(stars.values()) != {2}:
        raise ValueError("unpaired meridian")
    return dict(
        panels=panels,
        lower_det_R=str(min(d for d, _ in split)),
        upper_kappa2_R_squared=str(max(k for _, k in split)),
        stations=len(stars),
        lower_det=str(min(d for d, _, _ in records)),
        upper_kappa2_prism_squared=str(max(k for _, k, _ in records)),
        upper_kappa2_tet_squared=str(
            30 * max(k for _, k, tapered in records if tapered)
        ),
    )


if __name__ == "__main__":
    record = audit(Mixed())
    print(record)
    (Path(sys.argv[1]) / "geometry.json").write_text(
        json.dumps(record, indent=2) + "\n"
    )
