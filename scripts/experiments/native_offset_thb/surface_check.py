"""Independent global moment check using native boundary restrictions only."""

from itertools import product
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline
from material_intervals import REF, require, domain
from native_domain import setup, replay


def basis(p, k, segment):
    # Separate Gauss rules for each nonempty fragment of this partial face.
    start, end = [a / b for a, b in segment]
    t = np.array([a / b for a, b in p["knots"][k]])
    e = np.unique(t.clip(start, end))
    require(len(e) > 1 and e[0] == start and e[-1] == end, "invalid region")
    q, w = np.polynomial.legendre.leggauss(12)
    width = np.diff(e)[:, None] / 2
    x = (e[:-1, None] + width * (1 + q)).ravel()
    b = BSpline(t, np.eye(p["shape"][k]), p["degrees"][k])
    return b(x), b(x, 1), (width * w).ravel()


def surface(p, region):
    axis = region["axis"]
    top = region["upper"]
    a, b = [i for i in range(3) if i != axis]
    u, du, w = basis(p, a, region["domain"][0])
    v, dv, z = basis(p, b, region["domain"][1])
    # Restrict before any Cartesian projection. No volume Jacobian.
    points = (
        np.array(p["controls"], float)
        .reshape(*p["shape"], 4)
        .take(-int(top), axis=axis)
    )

    def apply(A, B):
        return np.einsum("mi,nj,ijh->mnh", A, B, points, optimize=True).reshape(-1, 4)

    h = apply(u, v)
    x = h[:, :3] / h[:, 3:]

    def tangent(g):
        return (g[:, :3] - x * g[:, 3:]) / h[:, 3:]

    normal = np.cross(tangent(apply(du, v)), tangent(apply(u, dv)))
    sign = (-1 if axis == 1 else 1) * (1 if top else -1)
    return x, normal * sign * np.outer(w, z).reshape(-1, 1)


def moments(d, body, powers):
    nets = {p["id"]: p for p in body["parents"]}
    lengths = np.ptp(d.box, axis=1)
    out = np.zeros((len(powers), 3))
    area = 0.0
    for face in body["boundary_regions"]:
        f = face["region"]
        x, n = surface(nets[f["parent"]], f)
        t = ((x - d.origin) @ d.axes.T - d.box[:, 0]) / lengths
        flux = n @ d.axes.T
        if face["lineage"]["role"] == "cap_end":
            area += flux[:, 2].sum()
        values = np.prod(t[:, None, :] ** powers, axis=-1)
        out += values.T @ (flux * t * lengths) / (powers + 1)
    return out, area


def interval_moments(d, D, powers):
    out = np.ones((len(D), len(powers)))
    for k in range(3):
        a, b = d.box[k]
        left, right = D[:, 1 + 2 * k : 3 + 2 * k].T
        lower = (left - a) / (b - a)
        r = (right - a) / (b - a)
        avg = np.column_stack(
            [np.ones(len(D)), (lower + r) / 2, (lower * lower + lower * r + r * r) / 3]
        )
        out *= (
            avg[:, powers[:, k]] * np.where(left == right, 1.0, right - left)[:, None]
        )
    return D[:, 0] @ out


if __name__ == "__main__":
    d, _, t, st = setup()
    body = replay()
    powers = np.array([a for a in product(range(3), repeat=3) if sum(a) <= 2])
    flux, area = moments(d, body, powers)
    D, _, _ = domain(t.physical, st[0], 9, t)
    direct = interval_moments(d, D, powers)
    volume = json.loads((REF / "material.json").read_text())["orders"][-1]["after"]
    error = np.max(abs(flux - direct[:, None])) / volume
    spread = np.max(np.ptp(flux, axis=1)) / volume
    result = dict(
        powers=powers.tolist(),
        regions=len(body["boundary_regions"]),
        flux=flux.tolist(),
        intervals=direct.tolist(),
        max_difference=error,
        directional_spread=spread,
        area=area,
    )
    Path("surface.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    print(flux[0], area, error, spread)
    require(
        error < 1e-7 and spread < 1e-9 and abs(area - 3066.947842) < 0.001,
        "surface moments failed",
    )
