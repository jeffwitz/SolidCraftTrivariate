"""Meridians of the crossing stock. Allow a thin first wall for the bevel."""

import numpy as np
from src.exact.bernstein import Q, split, mul, align


def meridians(r, d, guide=None):
    # The shared bottom strip has lengths R-D and D; the vertical core
    # strips have heights R/2. All interior spokes have unit end gauges.
    j = r * Q(2, 5)
    origin = [Q(0), Q(0), Q(1)]
    a = [r - d, Q(0), Q(1)]
    b = [j, j, Q(1)]
    c = [Q(0), r / 2, Q(1)]
    arc = np.array([[r, Q(0), Q(1)], [r, r, Q(1)], [Q(0), 2 * r, Q(2)]])
    # As the first wall approaches half the radius the two strips
    # become symmetric. Shift their seam toward the angle bisector.
    # The quadratic circle parameter there is tan(pi/8); 5/12 is its
    # rational convergent. This splits the EXACT circle at a free point.
    t = Q(1, 2)
    if guide is not None and r < guide:
        fraction = (d / r - d / guide) / (Q(1, 2) - d / guide)
        t += fraction * (Q(5, 12) - t)
    for inner, curve in zip(([a, b], [b, c]), split(arc, t)):
        linear = np.array([1 / curve[0, 2], 1 / curve[-1, 2]])
        curve = np.stack([mul(p, linear) for p in curve.T], axis=1)
        yield np.stack(align(np.array(inner), curve))
    yield np.array([[origin, c], [a, b]])


def sweep_rim(r, d, z0, normal, sign, axis, starts, ends, guide=None):
    for strip, p in enumerate(meridians(r, d, guide)):
        x, z, w = p.transpose(2, 0, 1)

        def line(t):
            v = t[0] * w + t[1] * x
            n = normal * w + sign * x
            a, b = (n, v) if not axis else (v, n)
            return np.stack((a, b, z0 * w + z, w), axis=-1)

        tag = {(0, 1): "round"} if strip < 2 else {}
        yield strip, np.stack([line(starts), line(ends)], axis=2), tag
