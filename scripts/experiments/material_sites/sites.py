"""Geometry-only material sites and composite cubature on native maps."""

import json
import argparse
import numpy as np
from scipy.spatial import cKDTree
from run import mech, inputs
from physical_grid import gauss, evaluate_rule, boundary
from physical_thb_integration import pilot_geometry


def domain():
    body, job = inputs()
    cells, frame = mech.pg.prepare_grid(
        body, json.load(open("cells.json")), job, 21, 6, 0.001
    )
    m = mech.sweep_markers(body, cells, job, frame)
    h = frame["h"].mean()
    centers = []
    for row in m[m[:, 2].argsort()[::-1]]:
        if row[2] * h < 1:
            break
        if all(np.linalg.norm(row[:2] - p) > h for p in centers):
            centers.append(row[:2])
    f = dict(o=frame["origin"], rot=frame["axes"], tips=np.array(centers), h=h)
    return body, cells, job, f


def pitch(x, f):
    h = f["h"]
    width = f.get("width", h)
    d = (x[:, None, 1:] - f["tips"]) / width
    rho = (d * d).sum(2)
    a = (rho + 0.16 * 2.56) / (rho + 2.56)
    scale = a.prod(1)
    grad = scale[:, None] * (
        2 * d * (1 / (rho + 0.16 * 2.56) - 1 / (rho + 2.56))[:, :, None]
    ).sum(1)
    return scale * h, grad * (h / width)


def panels(c, f, face=None):
    frame = dict(axes=f["rot"], origin=f["o"], h=np.full(3, f["h"]))
    lines, p, deriv = pilot_geometry(c, frame, face)
    h, _ = pitch((p - f["o"]) @ f["rot"], f)
    deriv[:, 1:] *= (f["h"] / h)[:, None, None]
    speed = np.linalg.norm(deriv, axis=1).reshape(*map(len, lines), 3)
    edges = []
    for i, line in enumerate(lines):
        if len(line) == 1:
            edges.append(line)
            continue
        v = np.moveaxis(speed[..., i], i, 0).reshape(len(line), -1).max(1)
        arc = np.r_[0, np.cumsum(np.maximum(v[:-1], v[1:]) * np.diff(line))]
        count = max(1, int(np.ceil(arc[-1] / 1.8)))
        edges.append(np.interp(np.linspace(0, arc[-1], count + 1), arc, line))
    return edges


def nodes(c, edges, q, f, face=None):
    r, w = gauss(1, q)

    def rule(e):
        if len(e) == 1:
            return e, np.ones(1)
        d = np.diff(e)[:, None]
        return (e[:-1, None] + d * r).ravel(), (d * w).ravel()

    x, wt = evaluate_rule(
        c,
        np.array(c["field_degrees"]),
        np.asarray(c["field_xyz"]),
        [rule(e) for e in edges],
        face,
    )
    return np.column_stack(((x - f["o"]) @ f["rot"], wt))


def generate(fine=False):
    body, cells, job, f = domain()
    if fine:
        f["width"] = f["h"]
        f["h"] *= 0.60
    print("metric", f, flush=True)
    faces = [
        (c, (k, s), tag)
        for tag in sorted({a["feature"] for a in body["boundary_regions"]})
        for c, k, s in boundary(body, cells, tag)
    ]
    cargo = []
    for name, q in [("load", 16), ("surface", 3)]:
        data = np.vstack(
            [
                nodes(c, panels(c, f, b), q, f, b)
                for c, b, t in faces
                if name != "load" or t == job["loads"][0]["select"]["feature"]
            ]
        )
        if name == "load":
            np.save("load", data)
        else:
            cargo.append(data[:, :3])
    boxes = [panels(c, f) for c in cells]
    for q in (4, 6):
        data = np.vstack([nodes(c, b, q, f) for c, b in zip(cells, boxes)])
        print(q, len(data), data[:, 3].sum(), flush=True)
        if q == 4:
            cargo.append(data[:, :3])
        np.save("points%d" % q, data)
    rng = np.random.default_rng(4519)
    # Poisson thinning with priority to the actual physical walls.
    candidates = np.vstack([p[rng.permutation(len(p))] for p in cargo])
    scale = pitch(candidates, f)[0]
    tree = cKDTree(candidates)
    live = np.ones(len(candidates), bool)
    keep = []
    for i in range(len(live)):
        if not live[i]:
            continue
        keep.append(i)
        ids = np.asarray(tree.query_ball_point(candidates[i], f["h"]))
        ids = ids[live[ids]]
        d = candidates[ids] - candidates[i]
        dist = (d[:, 0] / f["h"]) ** 2 + (d[:, 1:] ** 2).sum(1) / (
            (scale[i] + scale[ids]) / 2
        ) ** 2
        live[ids[dist < 1]] = False
    a = candidates[keep]
    np.savez("sites", x=a, **f)
    print("kept", len(a), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--fine", action="store_true")
    generate(cli.parse_args().fine)
