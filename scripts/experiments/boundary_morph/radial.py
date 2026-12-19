"""Annular morph for a common visibility kernel. No global polar map across saddles."""

import numpy as np
from scipy.interpolate import BSpline, BPoly
from section_mesh import need, cross, area, roll


def directions(t):
    return np.stack((np.cos(t), np.sin(t)), axis=-1)


def sectors(p, center, t):
    q = p - center
    need((cross(q, roll(q)) > 0).all(), "no common radial kernel")
    angle = np.unwrap(np.arctan2(q[:, 1], q[:, 0]))
    need(angle[-1] - angle[0] < 2 * np.pi, "multiple winding")
    return (
        np.searchsorted(angle, (t - angle[0]) % (2 * np.pi) + angle[0], side="right")
        - 1
    )


def polygon_radii(loop, center, t):
    if area(loop) < 0:
        loop = loop[::-1]
    i = sectors(loop, center, t)
    a, b = loop[i] - center, roll(loop)[i] - center
    return cross(a, b) / cross(directions(t), b - a)


class RationalRim:
    """CCW rational Bernstein arcs, in local homogeneous XYW coordinates."""

    def __init__(self, arcs):
        self.arcs = [np.asarray(a, float) for a in arcs]
        for a, b in zip(self.arcs, self.arcs[1:] + self.arcs[:1]):
            need(len(a) >= 2 and (a[:, 2] > 0).all(), "invalid rim")
            need(np.array_equal(a[-1, :2] / a[-1, 2], b[0, :2] / b[0, 2]), "rim gap")
        self.starts = np.array([a[0, :2] / a[0, 2] for a in self.arcs])

    def radii(self, center, t):
        # Invert the original angular maps; there is no spline fit on either rim.
        ids = sectors(self.starts, center, t)
        rays = directions(t)
        rad = np.empty(len(t))
        for j, c in enumerate(self.arcs):
            pts = c[:, :2] / c[:, 2:] - center
            a, b = np.triu_indices(len(c), 1)
            need((cross(pts[a], pts[b]) > 0).all(), "non-monotone boundary angle")
            hit = ids == j
            if not hit.any():
                continue
            d = rays[hit]
            p = BPoly(c[:, None, :], [0, 1])
            lo = np.zeros(len(d))
            hi = lo + 1
            for _ in range(54):
                mid = (lo + hi) / 2
                h = p(mid)
                below = cross(h[:, :2] - center * h[:, 2:], d) > 0
                lo[below] = mid[below]
                hi[~below] = mid[~below]
            rad[hit] = np.linalg.norm(h[:, :2] / h[:, 2:] - center, axis=1)
            need(
                np.allclose(
                    rad[hit, None] * d,
                    h[:, :2] / h[:, 2:] - center,
                    rtol=0,
                    atol=1e-11 * rad[hit].max(),
                ),
                "boundary inverse",
            )
        return rad


def smooth_rows(angles, rows):
    # Periodic cubic B-splines on uniform angular stations. All free rows
    # use the same nonnegative weights. Do not interpolate individual offsets.
    n = len(rows)
    knots = np.arange(-3, n + 4, dtype=float)
    coeff = rows[np.arange(-1, n + 2) % n]
    return BSpline(knots, coeff, 3)(angles % (2 * np.pi) * (n / (2 * np.pi)))


def radial_basis(count, v):
    need(np.all((v >= 0) & (v <= 1)), "outside radial domain")
    knots = np.r_[np.zeros(3), np.linspace(0, 1, count - 2), np.ones(3)]
    return BSpline(knots, np.eye(count), 3)(v)


class Morph:
    """A radial spline with true physical boundary functions as end rows."""

    def __init__(self, guide, inner, outer, stations=512, steps=10):
        need(len(guide.rims) == 2 and not guide.merges, "split at mergers first")
        need(stations >= 4 and steps >= 2, "insufficient controls")
        self.center = guide.rims[1].mean(axis=0)
        self.rims = inner, outer
        angle = np.arange(stations) * 2 * np.pi / stations
        rows = [
            polygon_radii(guide.level(s)[0], self.center, angle)
            for s in np.linspace(0, 1, steps + 1)
        ]
        self.rows = np.stack(rows, axis=1)
        need(np.all(np.diff(self.rows, axis=1) > 0), "reversed guide order")
        self.controls(angle)

    def controls(self, t):
        inner, outer = [r.radii(self.center, t) for r in self.rims]
        c = np.column_stack((inner, smooth_rows(t, self.rows), outer))
        # Bracketing the end rows is tested only on requested rays.
        need((np.diff(c, axis=1) > 0).all(), "collar pinched on evaluation ray")
        return c

    def grid(self, t, v):
        c = self.controls(t)
        radius = radial_basis(c.shape[1], v) @ c.T
        return self.center + radius[..., None] * directions(t)[None, :, :]
