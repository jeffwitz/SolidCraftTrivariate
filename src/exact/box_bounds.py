"""Outward rational Bernstein hulls for closed spatial maps on [0,1]^3."""

import numpy as np
from .bernstein import Q, split, derivative, tensor_degree


def prod(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return min(p), max(p)


def minus(p, q):
    return p[0] - q[1], p[1] - q[0]


def times(v, a):
    return (v * a[0], v * a[1]) if v >= 0 else (v * a[1], v * a[0])


def cross(a, b):
    return [
        minus(prod(a[i], b[j]), prod(a[j], b[i])) for i, j in [(1, 2), (2, 0), (0, 1)]
    ]


def norm2(a):
    return sum(max(low_coord * low_coord, h * h) for col in a for low_coord, h in col)


def det(a, b, c):
    w = cross(a, b)
    return sum(prod(v, t)[0] for v, t in zip(w, c))


def lower_upper(cols):
    # The inverses use their own cofactor bounds, not a sampled singular value.
    a, b, c = cols
    low = det(a, b, c)
    if low <= 0:
        return None
    high = norm2(cols) * norm2((cross(a, b), cross(b, c), cross(c, a))) / (low * low)
    return low, high


def corner_det(net):
    p = net[0, 0, 0]
    a, b, c = [
        q[:3] * p[3] - p[:3] * q[3] for q in (net[1, 0, 0], net[0, 1, 0], net[0, 0, 1])
    ]
    return sum(
        u * v
        for u, v in zip(
            a,
            (
                b[1] * c[2] - b[2] * c[1],
                b[2] * c[0] - b[0] * c[2],
                b[0] * c[1] - b[1] * c[0],
            ),
        )
    )


def bounds(net, scales):
    h = net.reshape(-1, 4)
    w = h[:, 3]
    lo, hi = min(w), max(w)
    if lo <= 0:
        raise ValueError("weight")
    if lo != hi:
        net = net.copy()
        net[..., :3] -= net[..., 3:] * (h[0, :3] / w[0])
        xyz = net.reshape(-1, 4)[:, :3] / w[:, None]
        box = [(min(c), max(c)) for c in xyz.T]
    cols = []
    for i, k in enumerate(scales):
        d = derivative(np.moveaxis(net, i, 0)).reshape(-1, 4)
        hull = [(min(c), max(c)) for c in d.T]
        if lo == hi:
            cols.append([times(Q(k) / lo, b) for b in hull[:3]])
        else:
            cols.append(
                [
                    prod(minus(b, prod(x, hull[3])), (Q(k) / hi, Q(k) / lo))
                    for b, x in zip(hull, box)
                ]
            )
    return cols


def certify(net, kappa=50, limit=16, scales=(1, 1, 1)):
    cols = bounds(net, scales)
    proof = lower_upper(cols)
    if proof and proof[1] <= kappa * kappa:
        return (*proof, 1)
    if not limit:
        raise ValueError(
            f"orientation/quality not proved {tuple(round(float(x), 6) for x in proof) if proof else 'orientation'}"
        )
    # Floating point only selects an axis of proof subdivision; the
    # geometric decisions above and on both children are rational.
    a = net.astype(float)
    p = a[..., :3] / a[..., 3:]
    variation = np.zeros(3)
    for i in range(3):
        e = np.diff(p, axis=i) * (p.shape[i] - 1) * scales[i]
        for k in range(3):
            variation[k] += np.abs(np.diff(e, axis=k)).max(initial=0)
        variation[i] += np.abs(np.diff(a[..., 3], axis=i)).max(initial=0)
    axis = int(np.argmax(variation))
    h = list(scales)
    h[axis] *= 2
    children = split(np.moveaxis(net, axis, 0))
    low_coord, r = [
        certify(np.moveaxis(x, 0, axis), kappa, limit - 1, tuple(h)) for x in children
    ]
    return min(low_coord[0], r[0]), max(low_coord[1], r[1]), low_coord[2] + r[2]


def regularize(net):
    for k in range(3):
        if net.shape[k] < 3:
            net = tensor_degree(net, k, 2)
    if corner_det(net) < 0:
        return net[::-1], True
    return net, False


def same(a, b):
    if a.shape == b.shape:
        return np.array_equal(a, b)
    for k in range(2):
        d = max(a.shape[k], b.shape[k]) - 1
        a = tensor_degree(a, k, d)
        b = tensor_degree(b, k, d)
    return np.array_equal(a, b)
