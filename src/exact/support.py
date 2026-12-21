"""Exact C0 support simplification for trimmed tensor faces and edge chains."""

import numpy as np
from src.exact.bernstein import Q, elevate


def lower(net, degree):
    """Invert degree elevation in the first direction on every piece or abstain."""
    while degree > 1:
        pieces = []
        for start in range(0, len(net) - 1, degree):
            c = net[start : start + degree + 1]
            row = [c[0]]
            for i in range(1, degree):
                row.append((degree * c[i] - i * row[-1]) * Q(1, degree - i))
            if not np.array_equal(row[-1], c[-1]):
                return net, degree
            piece = np.stack(row)
            if np.any(piece[..., 3] <= 0):
                return net, degree
            if not np.array_equal(elevate(piece, degree), c):
                raise ValueError("inexact degree reduction")
            pieces.append(piece[int(start > 0) :])
        degree -= 1
        net = np.concatenate(pieces)
    return net, degree


def segment(net):
    """Recognise a straight regular bounded edge, regardless of speed."""
    v = net[:, :3] / net[:, 3:]
    d = v[-1] - v[0]
    for i, x in enumerate(d):
        if x:
            t = (v[:, i] - v[0, i]) / x
            return np.all(np.diff(t) >= 0) and np.array_equal(v, v[0] + t[:, None] * d)
    raise ValueError("closed edge chain")


def support(net, p, q):
    """Replace only the untrimmed support (degree pair 0,0 denotes a plane). Exact boundary edges still trim it.

    Positive weights bound each coordinate by the control hull. A regular
    planar disk is determined by its oriented boundary. For a sweep require
    a strictly monotone generator coordinate and unchanged transverse
    homogeneous net along the entire ruling, so UV inversion is unique.
    """
    w = net[..., 3:]
    xyz = net[..., :3] / w
    lo = xyz.min(axis=(0, 1))
    hi = xyz.max(axis=(0, 1))
    for k in range(3):
        if lo[k] == hi[k]:
            i, j = (k + 1) % 3, (k + 2) % 3
            a, b = xyz[1, 0] - xyz[0, 0], xyz[0, 1] - xyz[0, 0]
            det = a[i] * b[j] - a[j] * b[i]
            if not det:
                raise ValueError("singular planar corner")
            v = np.empty((2, 2, 4), dtype=object)
            v[..., :3] = lo
            v[..., 3] = Q(1)
            v[1, :, i] = hi[i]
            v[:, 1, j] = hi[j]
            return v if det > 0 else v[::-1], 0, 0
    for k in range(3):
        for flip in range(2):
            v = net.swapaxes(0, 1) if flip else net
            if not all(np.all(v[..., i] == v[:, :1, i]) for i in range(4) if i != k):
                continue
            # A monotone coordinate suffices; don't infer injectivity from samples.
            if not any(
                (np.all(d >= 0) or np.all(d <= 0)) and np.any(d)
                for d in (np.diff(v[:, 0, i] / v[:, 0, 3]) for i in range(3) if i != k)
            ):
                continue
            # The parent map is regular and injective on each ruling.
            # Keep its two actual ends and only linearize the ruling speed.
            out = v[:, [0, -1]]
            out, degree = lower(out, q if flip else p)
            return (out.swapaxes(0, 1), 1, degree) if flip else (out, degree, 1)
    net, p = lower(net, p)
    net, q = lower(net.swapaxes(0, 1), q)
    return net.swapaxes(0, 1), p, q


def exchange(net, degree, budget):
    """A bounded binary64 STEP view, never a native map or solver input.

    Limit only polynomial spans beyond the supported exchange degree.
    Interpolate exactly, then prove a convex-hull bound on the entire
    difference, including decimal round-trip to binary64. Endpoint
    interpolation commutes with the other direction's restriction and
    reversing a shared curve. No rational fit or unresolved deviation.
    """
    from src.exact.bernstein import interpolation, value

    limit = 16
    if degree <= limit:
        return net, degree
    if not np.all(net[..., 3] == 1):
        raise ValueError("unsupported high-degree rational STEP restriction")
    parts = []
    for i in range(0, len(net) - 1, degree):
        span = net[i : i + degree + 1]
        points = np.stack([value(span, Q(j, limit)) for j in range(limit + 1)])
        target = np.tensordot(interpolation(limit), points, axes=1)
        rounded = np.array([Q(float(x)) for x in target.flat]).reshape(target.shape)
        if abs(elevate(rounded, degree) - span).max() > budget:
            raise ValueError("STEP exceeds binary64 control envelope")
        parts.append(target[int(i > 0) :])
    return np.concatenate(parts), limit


def aligned(a, b):
    """Necessary tangent-plane test for combining neighbours in a STEP patch.

    Compare both endpoint tangent planes in exact coordinates. A crease is
    sufficient reason to stop the run; passing does not certify G1. The full
    piecewise C0 net and every trim are retained independently of this veto.
    """
    if not np.array_equal(a[-1], b[0]):
        return False
    for i, j in ((0, 1), (-1, -2)):
        v = np.stack((a[-1, i], a[-1, j], a[-2, i], b[1, i]))
        xyz = v[:, :3] / v[:, 3:]
        u, s, t = xyz[1:] - xyz[0]
        if np.dot(np.cross(u, s), t):
            return False
    return True
