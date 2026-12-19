"""Engineering readback on the sketch tools, all knot faces and a physical witness."""

import numpy as np
from scipy.optimize import least_squares
from history import require
from turn_sector import inverse, normal
from space import angle, grid


def boundaries(space, n=401):
    d = space.turn.d

    def local(q):
        return (q - d.origin) @ d.axes.T

    x = np.linspace(0, 1, n)
    side = bevel = 0.0
    for i, (arc, a, b) in enumerate(space.turn.sides):
        curve = arc(a + (b - a) * x)
        lip = curve + d.bevel * normal(arc(a + (b - a) * x, 1))
        q = local(grid(space, [angle(i, x), [0], [0, space.cut, 1]]))[:, 0]
        side = max(
            side,
            np.linalg.norm(q[:, 1:][:, :, [0, 2]] - curve[:, None, :], axis=-1).max(),
        )
        bevel = max(bevel, np.linalg.norm(q[:, 0][:, [0, 2]] - lip, axis=-1).max())
    pts = local(grid(space, [x, np.linspace(0, 1, 81), [1]]))[:, :, 0]
    bore = abs(inverse(space.turn.hit, pts[:, :, 0]) - pts[:, :, 1]).max()
    return dict(side=side, lip=bevel, bore=bore)


def witness(space, point):
    f = least_squares(
        lambda x: space.eval(x[None, :])[0] - point,
        [0.5, 0.5, 0.5],
        bounds=(0.0, 1.0),
        gtol=1e-13,
    )
    require(
        f.success and np.linalg.norm(f.fun) < 1e-10 * np.ptp(space.ctrl, axis=0).max(),
        "missed witness",
    )
    J = np.stack([space.eval(f.x[None, :], d)[0] for d in np.eye(3, dtype=int)], axis=1)
    gaps = [min(abs(s.t - x)) for s, x in zip(space.axes, f.x)]
    return dict(
        parameters=f.x.tolist(),
        inverse_error=np.linalg.norm(f.fun),
        knot_gaps=gaps,
        condition=np.linalg.cond(J),
    )


def stress(space, net, material, points):
    def gradient(C):
        return np.stack([grid(space, points, C, k) for k in range(3)], axis=-1)

    du = gradient(net) @ np.linalg.inv(gradient(space.xyz))
    e, nu = material["young_mpa"], material["poisson"]
    return (
        e
        / (2 * (1 + nu))
        * (
            du
            + du.swapaxes(-1, -2)
            + np.eye(3)
            * np.trace(du, axis1=-2, axis2=-1)[..., None, None]
            * (2 * nu / (1 - 2 * nu))
        )
    )


def contacts(space, U, mat):
    net = (space.P @ U).reshape(space.xyz.shape)
    knots = [np.unique(s.t) for s in space.axes]
    z = (np.polynomial.legendre.leggauss(3)[0] + 1) / 2
    points = [(t[:-1, None] + np.diff(t)[:, None] * z).ravel() for t in knots]
    out = {}
    for k, t in enumerate(knots):
        for h in t[1:-1]:

            def side(end):
                p = points.copy()
                p[k] = [np.nextafter(h, end)]
                return stress(space, net, mat, p)

            jump = np.linalg.norm(side(1.0) - side(0.0), axis=(-1, -2))
            tag = "smooth"
            if k == 0 and h == 0.5:
                tag = "sketch"
            if k == 2 and h == space.cut:
                tag = "lip"
            if tag != "smooth":
                end = space.r.t[4] if tag == "sketch" else space.crease_end
                inside = points[1] < end
                key = "smooth"
                rest = jump[:, ~inside]
                out[key] = max(out.get(key, 0), rest.max(initial=0))
                jump = jump[:, inside]
            out[tag] = max(out.get(tag, 0), jump.max())
    return out
