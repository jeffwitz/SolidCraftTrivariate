"""One shared geometric definition for OCC, quadrature and sleeve interface."""

import numpy as np
from scipy.interpolate import make_interp_spline
from material_intervals import inputs, contour, chart, hit, extrema, require

WIDTH = 0.75
TRAVEL = -0.001235415760227482
CORE = 500.0
SKIN = 2000.0
NU = 0.3


def offset(arcs):
    s = np.linspace(0, 1, 129)
    return [make_interp_spline(s, c(s)) for c in contour(arcs, WIDTH)]


def design():
    d, _ = inputs()
    b = offset(d.bore)
    s = offset(d.side)
    require(
        extrema(b, 1)[0][0] > min(c.c[:, 1].min() for c in d.bore)
        and extrema(b, 1)[1][0] < d.depth,
        "crossing depth",
    )
    return d, b, s


def in_skin(p):
    d, b, s = design()
    x, y, z = (p - d.origin).T

    def inside(arcs, value):
        lo, hi = hit(chart(arcs, [])[0], x)
        return (lo < value) & (value < hi)

    return inside(b, y) | (inside(s, z) & (y < d.depth + WIDTH))
