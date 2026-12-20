"""Exact sufficient planar Jacobian checks; Gauss areas and SVD readback."""

from collections import Counter
from fractions import Fraction as Q
from math import lcm
import numpy as np
from scipy.interpolate import BPoly
from edge_offset_oracle import split_homogeneous
from section import edges


def half(net):
    n, m, _ = net.shape
    a, b = split_homogeneous(net.reshape(n, -1), Q(1, 2))
    return [np.array(x, object).reshape(n, m, 2) for x in (a, b)]


def children(net):
    for sub in half(net):
        for piece in half(sub.swapaxes(0, 1)):
            yield piece.swapaxes(0, 1)


def prove(net, depth=0):
    # Both parameter intervals are halved equally. The common positive
    # factor to restore parent derivatives cancels from each inequality.
    scale = lcm(*(x.denominator for x in net.flat))
    a = np.vectorize(int, otypes=[object])(net * scale)
    u = np.diff(a, axis=0) * (len(a) - 1)
    v = np.diff(a, axis=1) * (a.shape[1] - 1)
    x, y = u.reshape(-1, 2).T
    z, w = v.reshape(-1, 2).T
    det = x[:, None] * w - y[:, None] * z
    ok = 50 * ((x * x + y * y)[:, None] + (z * z + w * w)) <= 2501 * det
    corners = [
        det[i, j]
        for i, j in [
            (0, 0),
            (u.shape[1] - 1, v.shape[1] - 1),
            (-u.shape[1], -v.shape[1]),
            (-1, -1),
        ]
    ]
    if min(corners) < 0:
        return "invalid"
    if min(corners) == 0:
        return "singular"
    if det.min() > 0:
        if ok.all():
            return "proved"
        if depth == 4 or not (ok[0, 0] and ok[-1, -1]):
            return "uncapped"
        # A child hull can be inconclusive on quality without losing this orientation.
        return (
            "proved"
            if all(prove(c, depth + 1) == "proved" for c in children(net))
            else "uncapped"
        )
    if depth == 4:
        return "unknown"
    states = [prove(c, depth + 1) for c in children(net)]
    return next(
        t
        for t in ["invalid", "singular", "unknown", "uncapped", "proved"]
        if t in states
    )


def sample(net, s):
    rows = []
    for n in net.shape[:2]:
        b = BPoly(np.eye(n)[:, None, :], [0, 1])
        rows.append((b(s), b(s, 1)))
    a = np.array(net, float)

    def apply(i, j):
        return np.einsum("pi,qj,ijd->pqd", rows[0][i], rows[1][j], a)

    return apply(0, 0), np.stack([apply(1, 0), apply(0, 1)], axis=-1)


def audit(patches):
    _, _, _, counts = edges(patches)
    x, w = np.polynomial.legendre.leggauss(6)
    records = []
    for net in patches:
        status = prove(net)
        _, j = sample(net, np.linspace(0, 1, 9))
        k = np.linalg.cond(j).max()
        if status == "proved" and not (
            k <= 50 * (1 + 1e-7) and np.linalg.det(j).min() > 0
        ):
            raise ValueError("contradiction")
        _, q = sample(net, (1 + x) / 2)
        area = float(w @ np.linalg.det(q) @ w / 4)
        records.append(
            dict(
                status=status,
                area=area,
                max_sample=float(k) if np.isfinite(k) else None,
            )
        )
    area = sum(r["area"] for r in records)
    hist = Counter(r["status"] for r in records)
    return dict(
        count=len(records),
        states=dict(hist),
        area=area,
        proved=hist["proved"] / len(records),
        proved_area=sum(r["area"] for r in records if r["status"] == "proved") / area,
        **counts,
    ), records
