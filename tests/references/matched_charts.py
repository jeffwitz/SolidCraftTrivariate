"""Integration-only pullbacks of the already certified mixed section stream."""

from itertools import product

import numpy as np
from mixed_fem_points import weights
from mixed_sections import bounds, read
from physical_grid import basis


def section(a, xyz):
    t, u, v = xyz.T
    x, y, Y, z, Z = (weights(t) @ a.T).T
    return np.column_stack((x, y + u * (Y - y), z + v * (Z - z))), np.ones(len(t))


def collar(a, xyz):
    u, v, t = xyz.T
    z, Z, x, X, p, P, y, Y, q, Q = a
    w = 1 + t * t
    c = 2 * t * t / w

    def side(s, lo, hi, end_lo, end_hi):
        return (1 - s) * (lo + (end_lo - lo) * c) + s * (hi + (end_hi - hi) * c)

    return np.column_stack(
        (side(u, x, X, p, P), side(v, y, Y, q, Q), z + (Z - z) * 2 * t / w)
    ), w


def control_area(a):
    # The top footprint integrates degree 2 times degree 3 in the sweep.
    t, w = np.polynomial.legendre.leggauss(3)
    t = (t + 1) / 2
    dx = 3 * np.column_stack(((1 - t) ** 2, 2 * t * (1 - t), t**2)) @ np.diff(a[0])
    return float((w * dx) @ (weights(t) @ (a[2] - a[1])) / 2)


def charts(path, job):
    with path.open() as fp:
        m = read(fp)
    if m["count"] != 449 or m["partial"] != 24:
        raise ValueError("unexpected mixed history")
    hi = bounds(m)[1][2]
    cells = []
    body = dict(parents=[], boundary_regions=[])
    area = 0.0
    for key, deg, evaluate in [
        ("sections", (3, 1, 1), section),
        ("caps", (1, 1, 2), collar),
    ]:
        nodes = np.array(list(product(*(np.linspace(0, 1, p + 1) for p in deg))))
        for row in m[key]:
            a = np.array(row, float)
            x, w = evaluate(a, nodes)
            name = str(len(cells))
            c = dict(
                native_parent_id=name,
                domain=[[0.0, 1.0]] * 3,
                field_degrees=list(deg),
                field_weights=w,
                field_xyz=m["origin"] + x @ m["axes"].T,
            )
            cells.append(c)
            # The existing boundary iterator needs only parameter endpoints,
            # cell identity and the region. All data stay in this process.
            body["parents"].append(dict(id=name, knots=[[(0, 1), (1, 1)]] * 3))
            if key == "sections":
                if not all(v == hi for v in row[4]):
                    continue
                area += control_area(a)
            else:
                if row[1] != hi:
                    raise ValueError("round ends below the loaded plane")
                area += (a[5] - a[4]) * (a[9] - a[8])
            region = dict(
                parent=name, axis=2, upper=True, domain=[[(0, 1), (1, 1)]] * 2
            )
            body["boundary_regions"].append(
                dict(feature=job["loads"][0]["select"]["feature"], region=region)
            )
    if len(cells) != m["count"]:
        raise ValueError("incomplete chart stream")
    audit = verify(m, cells)
    return (
        body,
        cells,
        dict(
            volume_mm3=m["volume"],
            area_mm2=area,
            partial=m["partial"],
            loaded=len(body["boundary_regions"]),
            **audit,
        ),
    )


def verify(m, cells):
    """Check the interpolation away from its nodes against the section laws."""
    points = np.array(list(product([0.13, 0.47, 0.86], repeat=3)))
    err = 0.0
    min_det = np.inf
    for i, cell in enumerate(cells):
        v, _, jac = basis(cell, points)
        min_det = min(min_det, float(np.linalg.det(jac).min()))
        local = (v @ cell["field_xyz"] - m["origin"]) @ m["axes"]
        if i < len(m["sections"]):
            s = np.array(m["sections"][i], float)
            t, u, b = points.T
            a = np.broadcast_to(s, (len(t), *s.shape))
            for _ in range(3):
                a = (1 - t[:, None, None]) * a[:, :, :-1] + t[:, None, None] * a[
                    :, :, 1:
                ]
            x, y, Y, z, Z = a[:, :, 0].T
            expect = np.column_stack((x, (1 - u) * y + u * Y, (1 - b) * z + b * Z))
        else:
            c = np.array(m["caps"][i - len(m["sections"])], float)
            u, b, t = points.T
            theta = 2 * np.arctan(t)
            q = c[[2, 3, 6, 7]]
            x, X, y, Y = q[:, None] + np.outer(c[[4, 5, 8, 9]] - q, 1 - np.cos(theta))
            expect = np.column_stack(
                (
                    (1 - u) * x + u * X,
                    (1 - b) * y + b * Y,
                    c[0] + (c[1] - c[0]) * np.sin(theta),
                )
            )
        err = max(err, float(np.max(abs(local - expect))))
    if not (min_det > 0 and err < 1e-10):
        raise ValueError("integration chart evaluation")
    return dict(max_point_error_mm=err, min_sample_det=min_det)
