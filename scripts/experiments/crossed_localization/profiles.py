"""One physical contour and identical material points for all methods."""

import os
import json
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import BSpline

A = Path(os.environ["A"])
Y = (-19.4705, -14.0)
OFFSETS = (0.5, 1.0)


def wall():
    body = json.loads((A / "feature.json").read_text())["body"]
    parents = {p["id"]: p for p in body["parents"]}
    pieces = []
    for r in body["boundary_regions"]:
        if "side-profile" not in r["feature"] or not r["feature"].endswith("/wall"):
            continue
        e = r["region"]
        p = parents[e["parent"]]
        assert p["degrees"] == [3, 1, 1] and e["axis"] == 1
        h = np.array(p["controls"], float).reshape(*p["shape"], 4)
        w = np.take(h, -int(e["upper"]), axis=e["axis"])
        if not np.allclose(w[:, -1, 1] / w[:, -1, 3], -25):
            continue
        np.testing.assert_allclose(
            w[:, 0, :3][:, [0, 2]] / w[:, 0, 3:], w[:, 1, :3][:, [0, 2]] / w[:, 1, 3:]
        )
        assert np.min(w[:, 0, 1] / w[:, 0, 3]) > max(Y)
        knots = np.array([a / b for a, b in p["knots"][0]])
        c = w[:, -1][:, [0, 2, 3]]
        side = 1 if e["upper"] else -1
        pieces.append((side, c[0, 0] / c[0, 2], BSpline(knots, c, 3)))
    for side, x, b in sorted(pieces, key=lambda item: (-item[0], item[0] * item[1])):
        breaks = np.unique(b.t)[::side]
        for lo, hi in zip(breaks, breaks[1:]):
            yield b, lo, hi


def curve(b, t, side):
    h, d, dd = (b(t, nu=k) for k in range(3))
    x = h[:, :2] / h[:, 2:]
    v = (d[:, :2] - x * d[:, 2:]) / h[:, 2:]
    a = (dd[:, :2] - 2 * v * d[:, 2:] - x * dd[:, 2:]) / h[:, 2:]
    speed = np.linalg.norm(v, axis=1)
    k = np.abs(v[:, 0] * a[:, 1] - v[:, 1] * a[:, 0]) / speed**3
    return np.column_stack((x, side * v / speed[:, None], k))


def profile(n=801):
    spans = []
    for b, lo, hi in wall():
        t = np.linspace(np.nextafter(lo, hi), np.nextafter(hi, lo), n)
        spans.append(curve(b, t, np.sign(hi - lo)))
    start, end = (
        np.array([c[0] for c in spans]),
        np.roll([c[-1] for c in spans], 1, axis=0),
    )
    gap = np.linalg.norm(start[:, :2] - end[:, :2], axis=1).max()
    turn = np.linalg.norm(start[:, 2:4] - end[:, 2:4], axis=1).max()
    print(
        "spans, maximum join gap (mm), maximum tangent angle (deg)",
        len(spans),
        gap,
        np.degrees(2 * np.arcsin(turn / 2)),
    )
    assert gap < 1e-7
    pts = np.vstack(spans)
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts[:, :2], axis=0), axis=1))]
    count = int(np.ceil(s[-1] / 0.04))
    grid = s[-1] * (np.arange(count) + 0.5) / count
    x, z, tx, tz, k = [np.interp(grid, s, v) for v in pts.T]
    xz = np.column_stack((x, z))
    normal = np.column_stack((tz, -tx))
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    assert np.sum(x * np.roll(z, -1) - z * np.roll(x, -1)) > 0
    peak = pts[pts[:, 4].argmax()]
    print("curvature maximum, radius", peak, 1 / peak[4])
    return dict(
        s=grid,
        xz=xz,
        normal=normal,
        k=k,
        peak=peak,
        join_gap=gap,
        turn=turn,
        sides=np.column_stack((start, end)),
    )


def points(p, offsets=OFFSETS):
    def layer(y, offset):
        x, z = (p["xz"] + offset * p["normal"]).T
        return np.column_stack((x, np.full_like(x, y), z))

    return np.array([[layer(y, d) for d in offsets] for y in Y])


def iga(xyz):
    from physical_grid import field

    model = json.loads((A / "grid21q12.json").read_text())
    model["coefficients"] = np.asarray(model["coefficients"])
    material = json.loads((A / "job.json").read_text())["material"]
    values = []
    for part in np.array_split(xyz.reshape(-1, 3), 1 + xyz.size // 60000):
        _, s = field(model, part, material)
        dev = s - np.trace(s, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        values.extend(np.sqrt(1.5 * np.sum(dev**2, axis=(1, 2))))
    return np.array(values).reshape(xyz.shape[:-1])


def load(name):
    from fem import system, vm, stress, n

    mesh, _, g = system(name)
    g.vec.FV().NumPy()[:] = np.load(name + ".npy")

    def evaluate(xyz, strict=True):
        x = xyz.reshape(-1, 3)
        mp = mesh(*x.T)
        ok = mp["nr"] >= 0
        if strict and not ok.all():
            raise ValueError(f"{(~ok).sum()} missing probes, first {x[~ok][0]}")
        err = np.linalg.norm(n.CF((n.x, n.y, n.z))(mp[ok]) - x[ok], axis=1)
        bad = np.flatnonzero(ok)[~np.isfinite(err) | (err > 1e-6)]
        if len(bad):
            if strict:
                raise ValueError(f"inversion error {err.max()}")
            print(
                "masked raster inversions",
                len(bad),
                "maximum error",
                err.max(),
                "first point",
                x[bad[0]],
            )
            ok[bad] = False
        out = np.full(len(x), np.nan)
        out[ok] = vm(stress(g, name.startswith("P")))(mp[ok]).ravel()
        return out.reshape(xyz.shape[:-1])

    return evaluate


if __name__ == "__main__":
    p = profile()
    xyz = points(p)
    a = iga(xyz)
    surface = iga(points(p, [0]))[:, 0]
    np.savez("probes.npz", **p, xyz=xyz, iga=a, surface=surface)
    print("IGA", a.max(-1), surface.max(-1))
    for name in sys.argv[1:]:
        b = load(name)(xyz)
        np.save(name + "-probes.npy", b)
        print(name, b.max(-1), b.argmax(-1))
