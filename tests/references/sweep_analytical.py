"""Closed forms in physical coordinates. No kernel, mesh or solver imports."""

import numpy as np


def torsion(points, center, rate=0.001):
    x, y, z = points.T
    shear = rate * np.column_stack((center[1] - y, x - center[0], np.zeros_like(z)))
    stress = np.zeros((len(z), 3, 3))
    stress[:, :, 2] = stress[:, 2, :] = shear
    return shear * z[:, None], stress


def kirsch(points, a):
    x, y, z = points.T
    t = np.arctan2(y, x)
    u = (a / np.hypot(x, y)) ** 2
    c = np.cos(2 * t)
    s = np.sin(2 * t)
    rr = 50 * ((1 - u) + (1 - u) * (1 - 3 * u) * c)
    tt = 50 * ((1 + u) - (1 + 3 * u * u) * c)
    rt = -50 * (1 - u) * (1 + 3 * u) * s
    cyl = np.zeros((len(z), 3, 3))
    cyl[:, 0, 0] = rr
    cyl[:, 1, 1] = tt
    cyl[:, 0, 1] = cyl[:, 1, 0] = rt
    cyl[:, 2, 2] = 0.3 * (rr + tt)
    axes = np.zeros_like(cyl)
    axes[:, 2, 2] = 1
    axes[:, 0, 0] = axes[:, 1, 1] = np.cos(t)
    axes[:, 1, 0] = np.sin(t)
    axes[:, 0, 1] = -np.sin(t)
    return axes @ cyl @ axes.transpose(0, 2, 1)
