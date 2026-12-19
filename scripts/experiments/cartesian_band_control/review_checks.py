"""Post-review checks on frozen arrays. No approximate-space construction or fitting."""

import json
from math import isqrt
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from chart_check import patches, integers
from carriers import Cartesian
from bands import Band
from material_intervals import REF, inputs, require
from read_field import inverse
from assess import reference

ROOT = REF.parent
ARCHIVE = ROOT / "cartesian-band-control"


def vm(z):
    p = np.linalg.eigvalsh(z)
    return np.linalg.norm(p - np.roll(p, 1, axis=-1), axis=-1) / np.sqrt(2)


def seam_lower(b, point):
    """Integer Bernstein boxes, including projected boxes normal to each chord."""
    net, scale = patches(b)
    edges = np.unique(b.u.t)
    i = np.searchsorted(edges, 0.5)
    require(
        edges[i] == 0.5 and np.array_equal(net[i, :, 0], net[i - 1, :, -1]),
        "middle seam",
    )
    peak, den = integers(point)
    bounds = []
    for curve in net[i, :, 0]:
        delta = curve * den - peak * scale
        x, z = curve[-1] - curve[0]
        lower = 0
        for axis in ([1, 0], [0, 1], [-z, x]):
            v = delta @ axis
            gap = max(v.min(), -v.max(), 0)
            squared = (gap * 10**6) ** 2 // (
                sum(t * t for t in axis) * (scale * den) ** 2
            )
            lower = max(lower, isqrt(squared))
        bounds.append(lower)
    return min(bounds) / 1e6


def jet(b, u, r, y):
    _, _, (v, dx, dz) = b.plane(u, r)
    w = b.depth(y, 0)
    dy = b.depth(y, 1)
    g = np.stack([a.T @ f for a, f in [(dx, w), (v, dy), (dz, w)]], axis=-1)
    return dict(window=v.sum() * w.sum(), max_gradient=np.linalg.norm(g, axis=-1).max())


def locate(d, xyz):
    p = (xyz - d.origin) @ d.axes.T
    xz = p[[0, 2]]
    hits = []
    for clear in (False, True):
        b = Band(d, clear)
        if not b.y0 < p[1] < b.y1:
            continue
        uv, ok = inverse(b, xz[None, :])
        if not ok[0]:
            continue
        u, r = uv.T
        y = p[1:2]
        res = np.linalg.norm(b.plane(u, r, geom=True)[0] - xz)
        require(res < 1e-9, "inverse residual")

        def dist(t):
            return np.linalg.norm(
                b.plane(np.array([0.5]), np.array([t]), geom=True)[0] - xz
            )

        b.r.extrapolate = True
        knots = np.unique(b.r.t[b.r.t <= b.end])
        knots[0] = -1 / 1024
        trial = min(
            min(
                dist(a),
                dist(c),
                minimize_scalar(dist, method="bounded", bounds=(a, c)).fun,
            )
            for a, c in zip(knots, knots[1:])
        )
        lower = seam_lower(b, xz)
        require(lower <= trial, "projection inconsistency")
        hits.append(
            dict(
                peak=xyz.tolist(),
                band="right" if clear else "left",
                uv=uv[0].tolist(),
                residual=res,
                seam_lower_mm=lower,
                seam_trial_mm=trial,
                angular=b.u(u)[:, b.active].sum(),
                offset=jet(b, u, r, y),
                cart=jet(Cartesian(d, clear), u, r, y),
            )
        )
    require(len(hits) == 1, "ambiguous or missing peak chart")
    return hits[0]


def sensitivity(f, c, o, g):
    """Distance from reference f to the bisector; project the observed L4 shift."""
    direction = (c - o) / np.linalg.norm(c - o)
    margin = (0.5 * (c + o) - f) @ direction
    tie = f + margin * direction
    np.testing.assert_allclose(
        np.linalg.norm(tie - o), np.linalg.norm(tie - c), atol=1e-12, rtol=0
    )
    shift = g - f
    projection = shift @ direction
    require(
        (margin > projection) == (np.linalg.norm(g - o) < np.linalg.norm(g - c)),
        "projected rank",
    )
    scale = np.linalg.norm(f)
    return dict(
        margin=margin / scale,
        projection=projection / scale,
        mesh_shift=np.linalg.norm(shift) / scale,
    )


def split(f, a, b, near):
    x = (a - f) ** 2
    reduction = x - (b - f) ** 2
    return [reduction[m].sum() / x.sum() for m in (near, ~near)]


def compare(xyz, ref, second, fields):
    f, g = vm(ref), vm(second)
    peak = f.argmax()
    near = np.linalg.norm(xyz - xyz[peak], axis=-1) <= 0.5
    require(0 < near.sum() < len(near), "empty subset")
    bare, c, o = map(vm, fields.values())
    out = dict(
        inside=int(near.sum()),
        bare_to_cart=split(f, bare, c, near),
        bare_to_offset=split(f, bare, o, near),
        cart_to_offset=split(f, c, o, near),
        **sensitivity(f, c, o, g),
    )
    for k, t in fields.items():
        out[k] = dict(
            vm=np.linalg.norm(vm(t) - g) / np.linalg.norm(g),
            tensor=np.linalg.norm(t - second) / np.linalg.norm(second),
        )
    return out


def main():
    xyz, ref, fem = reference()
    second = np.load("platen-stress.npy")
    info = json.loads(Path("platen-fem.json").read_text())
    require(
        info["d"] == fem["d"]
        and max(info[k] for k in ("residual", "trace", "balance")) < 1e-8,
        "FEM gates",
    )
    require(second.shape == ref.shape and np.isfinite(second).all(), "FEM fields")
    tensors = {
        **np.load(ROOT / "native-offset-thb/stresses.npz"),
        **np.load(ARCHIVE / "cartesian.npz"),
    }
    d = inputs()[0]
    lines = []
    for ij in np.ndindex(2, 2):
        peak = xyz[ij][vm(ref[ij]).argmax()]
        line = locate(d, peak)
        for q in ("6", "9"):
            fields = {a: tensors[a + "Yq" + q][ij] for a in ("bulk", "cart", "offset")}
            line[q] = compare(xyz[ij], ref[ij], second[ij], fields)
        lines.append(line)
        print(line, flush=True)
    retained = all(
        line[q]["offset"]["vm"] < line[q]["cart"]["vm"] and line[q]["margin"] > 0
        for line in lines[::2]
        for q in ("6", "9")
    )
    result = dict(fem_L4=info, lines=lines, primary_ordering_retained=retained)
    Path("review.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
