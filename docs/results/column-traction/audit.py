"""Independent wall normals and surface quadrature on the native rational geometry."""

import csv
import json
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import BSpline


def norm(v):
    return np.linalg.norm(v, axis=-1)


def wall(parent, side, probes):
    axis = side["axis"]
    direction = 1 - axis
    net = np.asarray(parent["controls"], float).reshape(*parent["shape"], 4)
    line = net.take(-1 if side["upper"] else 0, axis=axis)[:, 0]
    curve = BSpline(
        [a / b for a, b in parent["knots"][direction]],
        line,
        parent["degrees"][direction],
        extrapolate=False,
    )
    t = probes[:, direction]
    h, d = curve(t), curve(t, 1)
    xy = h[:, :2] / h[:, 3, None]
    tangent = (d[:, :2] - xy * d[:, 3, None]) / h[:, 3, None]
    length = norm(tangent)
    assert np.all(length > 0)
    sign = (1 if side["upper"] else -1) * (1 if axis == 0 else -1)
    orient = (
        sign
        * np.column_stack((tangent[:, 1], -tangent[:, 0], np.zeros(len(t))))
        / length[:, None]
    )
    (start, end), _ = side["domain"]
    fraction = end[0] / end[1] - start[0] / start[1]
    return xy, orient, length * fraction * np.ptp(probes[:, 2])


def geometry(samples, data):
    by_id = {p["id"]: p for p in data["parents"]}
    full = [[[0, 1], [1, 1]], [[0, 1], [1, 1]]]
    partial = np.zeros(len(samples), bool)
    pos = np.empty((len(samples), 3))
    normals = np.empty((len(samples), 2, 3))
    area = np.zeros(len(samples))
    for i, link in enumerate(data["interfaces"]):
        mask = samples[:, 0] == i
        assert mask.sum() == 210
        for j, key in enumerate(("first", "second")):
            side = link[key]
            partial[mask] |= side["domain"] != full
            uvz = samples[mask, 4 + 3 * j : 7 + 3 * j]
            xy, n, ds = wall(by_id[side["parent"]], side, uvz)
            x = np.column_stack((xy, uvz[:, 2]))
            if not j:
                pos[mask] = x
                area[mask] = ds * samples[mask, 3]
            else:
                assert norm(pos[mask] - x).max() < 1e-10
                assert abs(area[mask] - ds * samples[mask, 3]).max() < 1e-10
            normals[mask, j] = n
    assert norm(normals.sum(axis=1)).max() < 1e-10
    assert partial.sum() == 52 * 210
    return pos, normals, area, partial


def traction(stress, n):
    jump = stress[:, 0] - stress[:, 1]
    t = np.einsum("nij,nj->ni", jump, n[:, 0])
    independent = (stress @ n[..., None]).sum(axis=1)[..., 0]
    assert norm(t - independent).max() < 1e-10
    return t


def check():
    n = np.array([[[0.6, 0.8, 0.0], [-0.6, -0.8, 0.0]]])
    s = np.ones((1, 2, 3, 3))
    assert np.allclose(traction(s, n), 0)
    s[0, 0] += np.diag([2.0, 3.0, 5.0])
    assert np.allclose(traction(s, n), [[1.2, 2.4, 0.0]])
    s[0, 0] = s[0, 1] + np.outer([0.8, -0.6, 0], [0.8, -0.6, 0])
    assert np.allclose(traction(s, n), 0)


def summary(h, samples, xyz, distance, area, partial, jump):
    on = distance <= 1e-9
    zones = {
        "all": distance >= 0,
        "away": distance > 1,
        "near": (~on) & (distance <= 1),
        "inner": (~on) & (distance <= 0.1),
        "edge": on,
    }
    for scope, subset in [
        ("combined", distance >= 0),
        ("partial", partial),
        ("full", ~partial),
    ]:
        for zone, region in zones.items():
            for kind, used in [
                ("all", region),
                ("original", region & (area == 0)),
                ("quadrature", region & (area > 0)),
            ]:
                mask = used & subset
                if not mask.any():
                    continue
                k = np.argmax(np.where(mask, jump, -1))
                total = area[mask].sum()
                rms = (
                    np.sqrt(np.average(jump[mask] ** 2, weights=area[mask]))
                    if total
                    else ""
                )
                yield [
                    h,
                    scope,
                    zone,
                    kind,
                    mask.sum(),
                    total,
                    rms,
                    jump[k],
                    int(samples[k, 0]),
                    *xyz[k],
                    distance[k],
                    int(partial[k]),
                ]


def audit(body, out):
    check()
    data = json.loads(body.read_text())
    levels = [h for h in (4, 3, 2) if (out / f"h{h}.npz").exists()]
    assert levels == [4, 3, 2], "incomplete comparison"
    rows = []
    for h in levels:
        with np.load(out / f"h{h}.npz") as f:
            if h == 4:
                g = f["samples"]
                pos, n, area, partial = geometry(g, data)
                centers = np.asarray([[10, 10], [10, 40], [70, 10], [70, 40]])
                radial = norm(pos[:, None, :2] - centers[None, :, :])
                distance = np.hypot(radial - 5, pos[:, 2, None] - 5).min(axis=1)
            assert np.array_equal(f["samples"], g)
            a = f["result"]
            dx = norm(a[:, :, :3] - pos[:, None, :]).max()
            du = norm(a[:, 0, 3:6] - a[:, 1, 3:6]).max()
            s = a[:, :, 6:].reshape(-1, 2, 3, 3)
            assert dx < 1e-10 and du < 1e-12
            assert np.max(abs(s - s.swapaxes(-1, -2))) < 1e-12
            t = traction(s, n)
            jump = 100 * norm(t) / 1.0
            print(h, f["info"][0], dx, du, flush=True)
            rows.extend(summary(h, g, pos, distance, area, partial, jump))
            np.savez_compressed(
                out / f"jump{h}.npz",
                xyz=pos,
                normal=n[:, 0],
                distance=distance,
                area=area,
                partial=partial,
                traction=t,
                percent=jump,
                wall=g[:, 0].astype(int),
            )
    with (out / "summary.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            "h,scope,zone,grid,pairs,area_mm2,rms_pct,max_pct,wall_zero_based,x_mm,y_mm,z_mm,distance_mm,partial".split(
                ","
            )
        )
        writer.writerows(rows)
    for r in rows:
        if r[1] == "combined" and r[3] == "all":
            print(r[0], r[2], r[4], r[6], r[7], r[8], r[9:12])


if __name__ == "__main__":
    audit(*map(Path, sys.argv[1:]))
